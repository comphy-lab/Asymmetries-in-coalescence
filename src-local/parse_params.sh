#!/bin/bash
# ==============================================================================
# parse_params.sh - Shell Library for Parameter File Parsing
#
# A reusable shell library for parsing parameter files and generating parameter
# sweep combinations. Designed for use with simulation workflows that need
# configurable parameters.
#
# Usage:
#   source src-local/parse_params.sh
#
# After sourcing, the following functions are available:
#   - parse_param_file <file>        Parse a parameter file
#   - get_param <key> [default]      Get a parameter value
#   - generate_sweep_cases <file>    Generate sweep case files
#   - validate_required_params ...   Check required parameters exist
#   - print_params                   Print all loaded parameters
#
# Parameter File Format:
#   key=value
#   # Comments start with #
#   key2=value2  # Inline comments are supported
#
# Example parameter file (default.params):
#   # Simulation parameters
#   OhOut=1e-2
#   RhoIn=1e-3
#   MAXlevel=12
#   tmax=40.0
#
# Author: Vatsal Sanjay
# Last updated: Jan 2026
# ==============================================================================

# Keys exported by the most recent successful parse_param_file call. The next
# parse unsets these so omitted keys do not leak, without touching unrelated
# PARAM_* names such as PARAM_FILE / PARAM_FILES in the launchers.
declare -ga COALESCENCE_PARSED_PARAM_KEYS=()

# ==============================================================================
# Function: parse_param_file
#
# Description:
#   Parse a parameter file and export all key=value pairs as environment
#   variables with a PARAM_ prefix. Comments and empty lines are skipped.
#
# Parameters:
#   $1 - Path to the parameter file
#
# Returns:
#   0 on success, 1 if the file is missing or a key is not a valid
#   shell identifier. A failed parse leaves the previous PARAM_* state.
#
# Side Effects:
#   Unsets PARAM_* keys from the previous parse, then exports
#   PARAM_<key> for each key in this file. A parse is not a merge:
#   a key omitted from the file is unset, so get_param falls back
#   to its default instead of leaking the previous file's value.
#   Unrelated PARAM_* names (PARAM_FILE, PARAM_FILES) are left alone.
#   A file key of FILE or FILES is ignored so those launcher names
#   cannot be overwritten or later unset.
#
# Example:
#   parse_param_file "default.params"
#   echo $PARAM_OhOut  # Prints: 1e-2
# ==============================================================================
parse_param_file() {
    local param_file=$1
    local key value
    local -a new_keys=()
    local -A new_vals=()

    if [ ! -f "$param_file" ]; then
        echo "ERROR: Parameter file $param_file not found" >&2
        return 1
    fi

    # Read the whole file first. A failed parse must leave the previous
    # PARAM_* state intact; only then drop the last file's keys.
    while IFS='=' read -r key value || [ -n "$key" ]; do
        # Skip comments and empty lines
        [[ "$key" =~ ^[[:space:]]*# ]] && continue
        [[ -z "$key" ]] && continue

        # Remove inline comments and whitespace using sed and xargs
        value=$(echo "$value" | sed 's/#.*//' | xargs)
        key=$(echo "$key" | xargs)

        # Skip if key or value is empty
        [ -z "$key" ] && continue
        [ -z "$value" ] && continue

        # FILE/FILES would export as PARAM_FILE / PARAM_FILES, which the
        # launchers already use for their own paths. Leave those names alone.
        case "$key" in
            FILE|FILES)
                echo "WARNING: ignoring reserved parameter key $key in $param_file" >&2
                continue
                ;;
        esac

        if ! [[ "$key" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]]; then
            echo "ERROR: invalid parameter key '$key' in $param_file" >&2
            return 1
        fi

        new_keys+=("$key")
        new_vals["$key"]="$value"
    done < "$param_file"

    # Drop keys from the previous parse so omitted entries fall back to
    # defaults instead of the last file. Do not glob PARAM_* — launchers
    # keep PARAM_FILE / PARAM_FILES in the same namespace.
    for key in "${COALESCENCE_PARSED_PARAM_KEYS[@]+"${COALESCENCE_PARSED_PARAM_KEYS[@]}"}"; do
        unset -v "PARAM_${key}"
    done
    COALESCENCE_PARSED_PARAM_KEYS=()

    for key in "${new_keys[@]}"; do
        export "PARAM_${key}=${new_vals[$key]}"
        COALESCENCE_PARSED_PARAM_KEYS+=("$key")
    done

    return 0
}

# ==============================================================================
# Function: get_param
#
# Description:
#   Retrieve a parameter value by key. Returns default value if not set.
#
# Parameters:
#   $1 - Parameter key (without PARAM_ prefix)
#   $2 - Default value (optional, defaults to empty string)
#
# Returns:
#   Prints the parameter value to stdout
#
# Example:
#   OhOut=$(get_param "OhOut" "1e-2")
#   MAXlevel=$(get_param "MAXlevel" "10")
# ==============================================================================
get_param() {
    local key=$1
    local default=${2:-}
    local var_name="PARAM_${key}"
    echo "${!var_name:-$default}"
}

# ==============================================================================
# Function: load_sweep_file
#
# Description:
#   Read a sweep configuration file as data. The file is never sourced or
#   evaluated, so a sweep file cannot run shell code in the caller, including
#   under --dry-run. Every launcher must load sweep files through this
#   function.
#
#   Accepted lines (anything else is an error):
#     # comment, or blank
#     BASE_CONFIG=<path>          characters [A-Za-z0-9._/+-], not starting
#                                 with '-'
#     CASE_START=<NNNN>           1000-9999
#     CASE_END=<NNNN>             1000-9999
#     OUTPUT_TEMPLATE=<template>  characters [A-Za-z0-9._/+{}-], not
#                                 starting with '-'
#     SWEEP_<name>=<v1>,<v2>,...  <name> a shell identifier other than
#                                 CaseNo/FILE/FILES; each value matches
#                                 (-[0-9.]|[A-Za-z0-9._+])[A-Za-z0-9._+-]* (no
#                                 empty entries)
#   Inline "# ..." comments, surrounding whitespace and one pair of matching
#   surrounding quotes are stripped from values. Duplicate keys are rejected.
#   The value character sets exclude shell metacharacters and the sed
#   delimiter/escape characters (| \ &) used when the launchers write case
#   files.
#
# Parameters:
#   $1 - Path to the sweep configuration file
#
# Returns:
#   0 on success, 1 on a missing file or any invalid line. On failure the
#   output variables are left unset/empty.
#
# Side Effects (globals):
#   BASE_CONFIG, CASE_START, CASE_END, OUTPUT_TEMPLATE  (empty if omitted)
#   SWEEP_VARS[]    sweep variable names, in file order (without SWEEP_)
#   SWEEP_VALUES[]  matching comma-separated value lists, whitespace removed
#
# Example:
#   load_sweep_file "$SWEEP_FILE" || exit 1
#   echo "$BASE_CONFIG $CASE_START-$CASE_END ${SWEEP_VARS[*]}"
# ==============================================================================
load_sweep_file() {
    local sweep_file=$1
    local line key value lineno=0 item
    local -A seen=()
    local -a new_vars=() new_values=() items=() clean=()
    local base_config="" case_start="" case_end="" output_template=""
    # A leading '-' must be followed by a digit or '.', so no value can be
    # read as an option (echo -n/-e/-E, xargs, sed) by downstream tools.
    local token_re='^(-[0-9.]|[A-Za-z0-9._+])[A-Za-z0-9._+-]*$'
    local name

    BASE_CONFIG=""
    CASE_START=""
    CASE_END=""
    OUTPUT_TEMPLATE=""
    SWEEP_VARS=()
    SWEEP_VALUES=()

    if [ ! -f "$sweep_file" ]; then
        echo "ERROR: Sweep file not found: $sweep_file" >&2
        return 1
    fi
    if [ ! -r "$sweep_file" ]; then
        echo "ERROR: Sweep file not readable: $sweep_file" >&2
        return 1
    fi

    while IFS= read -r line || [ -n "$line" ]; do
        lineno=$((lineno + 1))
        line=${line%$'\r'}
        # Values cannot contain '#', so everything after it is a comment.
        line=${line%%#*}
        # Trim surrounding whitespace.
        line="${line#"${line%%[![:space:]]*}"}"
        line="${line%"${line##*[![:space:]]}"}"
        [ -z "$line" ] && continue

        if ! [[ "$line" =~ ^([A-Za-z_][A-Za-z0-9_]*)[[:space:]]*=[[:space:]]*(.*)$ ]]; then
            echo "ERROR: $sweep_file:$lineno: expected KEY=VALUE, got: $line" >&2
            return 1
        fi
        key=${BASH_REMATCH[1]}
        value=${BASH_REMATCH[2]}

        # Strip one pair of matching surrounding quotes.
        if [[ "$value" =~ ^\"(.*)\"$ ]] || [[ "$value" =~ ^\'(.*)\'$ ]]; then
            value=${BASH_REMATCH[1]}
        fi

        if [ -n "${seen[$key]+x}" ]; then
            echo "ERROR: $sweep_file:$lineno: duplicate key $key" >&2
            return 1
        fi
        seen[$key]=1

        case "$key" in
            BASE_CONFIG)
                if ! [[ "$value" =~ ^[A-Za-z0-9._/+][A-Za-z0-9._/+-]*$ ]]; then
                    echo "ERROR: $sweep_file:$lineno: invalid BASE_CONFIG path: $value" >&2
                    return 1
                fi
                base_config=$value
                ;;
            CASE_START|CASE_END)
                if ! [[ "$value" =~ ^[1-9][0-9]{3}$ ]]; then
                    echo "ERROR: $sweep_file:$lineno: $key must be a 4-digit integer, got: $value" >&2
                    return 1
                fi
                if [ "$key" = CASE_START ]; then case_start=$value; else case_end=$value; fi
                ;;
            OUTPUT_TEMPLATE)
                if ! [[ "$value" =~ ^[A-Za-z0-9._/+{}][A-Za-z0-9._/+{}-]*$ ]]; then
                    echo "ERROR: $sweep_file:$lineno: invalid OUTPUT_TEMPLATE: $value" >&2
                    return 1
                fi
                output_template=$value
                ;;
            SWEEP_?*)
                name=${key#SWEEP_}
                # The suffix becomes a parameter-file key, so it must satisfy
                # parse_param_file's identifier rule. CaseNo is allocated by
                # the launcher and names the case directory; FILE/FILES are
                # reserved by parse_param_file.
                if ! [[ "$name" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]]; then
                    echo "ERROR: $sweep_file:$lineno: invalid sweep variable name $name" >&2
                    return 1
                fi
                case "$name" in
                    CaseNo|FILE|FILES)
                        echo "ERROR: $sweep_file:$lineno: $name cannot be swept" >&2
                        return 1
                        ;;
                esac
                # read drops a trailing empty field, so reject it explicitly.
                if [[ -z "$value" || "$value" =~ ,[[:space:]]*$ ]]; then
                    echo "ERROR: $sweep_file:$lineno: $key has an empty value" >&2
                    return 1
                fi
                IFS=',' read -r -a items <<< "$value"
                clean=()
                for item in "${items[@]}"; do
                    item="${item#"${item%%[![:space:]]*}"}"
                    item="${item%"${item##*[![:space:]]}"}"
                    if ! [[ "$item" =~ $token_re ]]; then
                        echo "ERROR: $sweep_file:$lineno: invalid value '$item' for $key (allowed: [A-Za-z0-9._+-])" >&2
                        return 1
                    fi
                    clean+=("$item")
                done
                new_vars+=("$name")
                new_values+=("$(IFS=','; printf '%s' "${clean[*]}")")
                ;;
            *)
                echo "ERROR: $sweep_file:$lineno: unsupported key $key (allowed: BASE_CONFIG, CASE_START, CASE_END, OUTPUT_TEMPLATE, SWEEP_<name>)" >&2
                return 1
                ;;
        esac
    done < "$sweep_file"

    BASE_CONFIG=$base_config
    CASE_START=$case_start
    CASE_END=$case_end
    OUTPUT_TEMPLATE=$output_template
    SWEEP_VARS=("${new_vars[@]+"${new_vars[@]}"}")
    SWEEP_VALUES=("${new_values[@]+"${new_values[@]}"}")
    return 0
}

# ==============================================================================
# Function: set_case_param
#
# Description:
#   Set KEY=VALUE in a generated case file so that parse_param_file reads
#   VALUE back. Every existing assignment of KEY, with any spacing around the
#   key or '=', is removed and one assignment is appended on its own line. A
#   final line without a newline is terminated first, so the appended line can
#   never merge with it.
#
# Parameters:
#   $1 - Case parameter file (modified in place)
#   $2 - Key (shell identifier)
#   $3 - Value (already validated by load_sweep_file / the caller)
#
# Returns:
#   0 on success, 1 on an invalid key or a failed write.
# ==============================================================================
set_case_param() {
    local file=$1 key=$2 value=$3
    if ! [[ "$key" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]]; then
        echo "ERROR: invalid parameter key '$key'" >&2
        return 1
    fi
    # Edit in place with sed, as the launchers always have: the file keeps its
    # mode, and sed treats it as text even if it contains odd bytes.
    sed -i'.bak' "/^[[:space:]]*${key}[[:space:]]*=/d" "$file" || return 1
    rm -f "${file}.bak"
    if [ -s "$file" ] && [ -n "$(tail -c 1 "$file")" ]; then
        printf '\n' >> "$file" || return 1
    fi
    printf '%s=%s\n' "$key" "$value" >> "$file"
}

# ==============================================================================
# Function: generate_sweep_cases
#
# Description:
#   Generate parameter files for all combinations in a parameter sweep.
#   Creates a Cartesian product of all SWEEP_* variables defined in the
#   sweep file.
#
# Parameters:
#   $1 - Path to the sweep configuration file
#
# Returns:
#   Prints path to temporary directory containing generated case files
#   Returns 1 on error
#
# Sweep File Format:
#   BASE_CONFIG=path/to/base.params    # Required: base parameter file
#   OUTPUT_TEMPLATE=output/{Rr}/{Oh}   # Output directory template
#   SWEEP_Rr=0.5,0.7,1.0               # Sweep variable (comma-separated)
#   SWEEP_Oh=1e-2,1e-3                 # Another sweep variable
#
# Generated Files:
#   Creates case_0000.params, case_0001.params, etc. in a temporary directory.
#   Each file contains the base configuration with sweep values overridden.
#
# Example:
#   cases_dir=$(generate_sweep_cases "sweep.params")
#   for case_file in "$cases_dir"/*.params; do
#       parse_param_file "$case_file"
#       # Run simulation with these parameters...
#   done
# ==============================================================================
generate_sweep_cases() {
    local sweep_file=$1

    if [ ! -f "$sweep_file" ]; then
        echo "ERROR: Sweep file $sweep_file not found" >&2
        return 1
    fi

    # Read the sweep file as data; never source it.
    load_sweep_file "$sweep_file" || return 1

    # Check if BASE_CONFIG is defined
    if [ -z "${BASE_CONFIG:-}" ]; then
        echo "ERROR: BASE_CONFIG not defined in sweep file" >&2
        return 1
    fi

    # Parse base configuration
    parse_param_file "$BASE_CONFIG" || return 1

    # Create temporary directory for generated cases
    local temp_dir
    temp_dir=$(mktemp -d "${TMPDIR:-/tmp}/sweep.XXXXXX") || return 1

    local sweep_vars=("${SWEEP_VARS[@]+"${SWEEP_VARS[@]}"}")
    local sweep_values=("${SWEEP_VALUES[@]+"${SWEEP_VALUES[@]}"}")

    if [ ${#sweep_vars[@]} -eq 0 ]; then
        echo "ERROR: No SWEEP_* variables found in $sweep_file" >&2
        rm -rf "$temp_dir"
        return 1
    fi

    # Generate cartesian product of sweep values
    local case_num=0

    # --------------------------------------------------------------------------
    # Recursive function: generate_recursive
    #
    # Recursively generates all combinations of sweep variable values.
    # At each level of recursion, iterates through values for one variable.
    # When all variables are assigned, creates a parameter file.
    #
    # Parameters:
    #   $1      - Current recursion depth (0 to num_sweep_vars-1)
    #   $2...   - Accumulated values for variables 0 to depth-1
    # --------------------------------------------------------------------------
    generate_recursive() {
        local depth=$1
        shift
        local current_values=("$@")

        if [ $depth -eq ${#sweep_vars[@]} ]; then
            # Base case: all variables assigned, create parameter file
            local case_file="${temp_dir}/case_$(printf "%04d" $case_num).params"
            local output_dir="${OUTPUT_TEMPLATE:-}"

            # Copy base config
            cp -- "$BASE_CONFIG" "$case_file" || return 1

            # Override with sweep values and build output directory path
            for i in "${!sweep_vars[@]}"; do
                local var="${sweep_vars[$i]}"
                local val="${current_values[$i]}"

                set_case_param "$case_file" "$var" "$val" || return 1

                # Replace placeholder in output template: {varname} -> value
                output_dir="${output_dir//\{${var}\}/${val}}"
            done

            # Set output directory in the case file
            if [ -n "$output_dir" ]; then
                set_case_param "$case_file" output_dir "$output_dir" || return 1
            fi

            case_num=$((case_num + 1))
            return 0
        fi

        # Recursive case: iterate through values for current variable
        local values="${sweep_values[$depth]}"
        IFS=',' read -ra value_array <<< "$values"

        for val in "${value_array[@]}"; do
            val=$(echo "$val" | xargs)  # Trim whitespace
            generate_recursive $((depth + 1)) ${current_values[@]+"${current_values[@]}"} "$val" || return 1
        done
    }

    # Start recursion with depth 0 and no accumulated values
    if ! generate_recursive 0; then
        echo "ERROR: failed to generate sweep cases from $sweep_file" >&2
        rm -rf "$temp_dir"
        return 1
    fi

    echo "$temp_dir"
    return 0
}

# ==============================================================================
# Function: validate_required_params
#
# Description:
#   Check that all required parameters have been loaded. Prints error messages
#   for any missing parameters.
#
# Parameters:
#   $@ - List of required parameter names (without PARAM_ prefix)
#
# Returns:
#   0 if all parameters are present, 1 if any are missing
#
# Example:
#   if ! validate_required_params OhOut RhoIn MAXlevel tmax; then
#       echo "Missing required parameters, exiting"
#       exit 1
#   fi
# ==============================================================================
validate_required_params() {
    local missing=0

    for param in "$@"; do
        local var_name="PARAM_${param}"
        if [ -z "${!var_name}" ]; then
            echo "ERROR: Required parameter '$param' not found" >&2
            missing=1
        fi
    done

    return $missing
}

# ==============================================================================
# Function: print_params
#
# Description:
#   Print all currently loaded parameters for debugging purposes.
#   Lists all environment variables with the PARAM_ prefix.
#
# Parameters:
#   None
#
# Returns:
#   Prints formatted parameter list to stdout
#
# Example:
#   parse_param_file "default.params"
#   print_params
#   # Output:
#   # Loaded parameters:
#   #   MAXlevel = 12
#   #   OhOut = 1e-2
#   #   ...
# ==============================================================================
print_params() {
    echo "Loaded parameters:"
    env | grep "^PARAM_" | sort | while IFS='=' read -r key value; do
        key="${key#PARAM_}"
        echo "  $key = $value"
    done
}

# ==============================================================================
# Function: validate_restart_file
#
# Description:
#   Validate a restart file exists, is non-empty, and is readable.
#   Provides clear error messages for each failure case.
#
# Parameters:
#   $1 - Path to restart file (optional, defaults to "restart")
#
# Returns:
#   0 if valid, 1 if invalid
#
# Example:
#   if ! validate_restart_file "restart"; then
#       echo "Cannot proceed without valid restart file"
#       exit 1
#   fi
# ==============================================================================
validate_restart_file() {
    local restart_file="${1:-restart}"

    if [ ! -f "$restart_file" ]; then
        echo "ERROR: Restart file not found: $restart_file" >&2
        return 1
    fi

    if [ ! -s "$restart_file" ]; then
        echo "ERROR: Restart file is empty: $restart_file" >&2
        return 1
    fi

    if [ ! -r "$restart_file" ]; then
        echo "ERROR: Restart file not readable: $restart_file" >&2
        return 1
    fi

    return 0
}
