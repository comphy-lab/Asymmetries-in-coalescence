"""Sweep files are data: no launcher may execute them as shell code."""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
PARSE_PARAMS = ROOT / "src-local" / "parse_params.sh"
SWEEP_UTILS = ROOT / "src-local" / "sweep_utils.sh"
LAUNCHERS = [
    "runParameterSweep.sh",
    "runSweepHamilton.sbatch",
    "runSweepHamilton-serial.sbatch",
    "runSweepSnellius.sbatch",
    "runSweepSnellius-serial.sbatch",
]
# `source "$SWEEP_FILE"`, `. "$sweep_file"`, `source $SWEEP_FILE`, ...
SOURCES_SWEEP = re.compile(r"^\s*(source|\.)\s+\"?\$\{?sweep_file", re.IGNORECASE)


def bash(script: str, cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["bash", "-c", script], cwd=cwd, capture_output=True, text=True, check=False
    )


class SweepFileParsingTest(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        self.marker = self.tmp / "pwned"

    def load(self, text: str) -> subprocess.CompletedProcess[str]:
        sweep = self.tmp / "sweep.params"
        sweep.write_text(text)
        return bash(
            f'source "{PARSE_PARAMS}"; load_sweep_file "{sweep}" || exit 1; '
            'echo "B=$BASE_CONFIG S=$CASE_START E=$CASE_END T=$OUTPUT_TEMPLATE"; '
            'for i in "${!SWEEP_VARS[@]}"; do echo "V ${SWEEP_VARS[$i]}=${SWEEP_VALUES[$i]}"; done',
            self.tmp,
        )

    def test_no_launcher_sources_the_sweep_file(self) -> None:
        for name in LAUNCHERS + ["src-local/parse_params.sh", "src-local/sweep_utils.sh"]:
            for number, line in enumerate((ROOT / name).read_text().splitlines(), 1):
                self.assertIsNone(SOURCES_SWEEP.match(line), f"{name}:{number}: {line}")
        for name in LAUNCHERS:
            self.assertIn("load_sweep_file", (ROOT / name).read_text(), name)

    def test_repository_sweep_file_parses(self) -> None:
        result = bash(
            f'source "{PARSE_PARAMS}"; load_sweep_file sweep.params && '
            'echo "$BASE_CONFIG|$CASE_START|$CASE_END|${SWEEP_VARS[*]}|${SWEEP_VALUES[0]}"',
            ROOT,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            result.stdout.strip(),
            "default.params|4000|4015|Rr OhOut zWall|1.00,2.00",
        )

    def test_valid_file_with_comments_quotes_and_spaces(self) -> None:
        result = self.load(
            "# header\n"
            "BASE_CONFIG = \"default.params\"  # inline\n"
            "CASE_START=1000\r\n"
            "CASE_END=1003\n"
            "OUTPUT_TEMPLATE=out/{Rr}/{Oh}\n"
            "SWEEP_Rr= 1.0 , 2.5\n"
            "  SWEEP_Oh=1e-2,-3.5E+1\n"
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            result.stdout.splitlines(),
            [
                "B=default.params S=1000 E=1003 T=out/{Rr}/{Oh}",
                "V Rr=1.0,2.5",
                "V Oh=1e-2,-3.5E+1",
            ],
        )

    def test_injected_lines_are_rejected_and_never_run(self) -> None:
        payloads = [
            f"touch {self.marker}",
            f"SWEEP_Rr=1.0\ntouch {self.marker}",
            f"SWEEP_Rr=$(touch {self.marker})",
            f"SWEEP_Rr=`touch {self.marker}`",
            f"SWEEP_Rr=1.0;touch {self.marker}",
            f"CASE_START=1000$(touch {self.marker})",
            f"PATH=/tmp\nSWEEP_Rr=1.0",
            "SWEEP_Rr=1.0|x",
            "SWEEP_Rr=1.0&x",
            "SWEEP_Rr=a\\b",
            "SWEEP_Rr=1,,2",
            "SWEEP_Rr=1.0\nSWEEP_Rr=2.0",
            "CASE_START=100",
            "CASE_START=0800",
            "SWEEP_Rr=1.0,2.0,",
            "SWEEP_Rr=-n",
            "SWEEP_Rr=1.0,-e",
            "SWEEP_CaseNo=..",
            "SWEEP_1x=1.0",
            "SWEEP_FILE=1.0",
            "OUTPUT_TEMPLATE=out/$(id)",
            "OUTPUT_TEMPLATE=out|x",
            "OUTPUT_TEMPLATE=-out",
        ]
        for payload in payloads:
            with self.subTest(payload=payload):
                result = self.load(f"BASE_CONFIG=default.params\n{payload}\n")
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("ERROR", result.stderr)
                self.assertFalse(self.marker.exists())
        # A malformed BASE_CONFIG must fail on the path check, not as a duplicate.
        for payload in (
            "BASE_CONFIG=a b",
            "BASE_CONFIG=--help",
            f"BASE_CONFIG=default.params;touch {self.marker}",
        ):
            with self.subTest(payload=payload):
                result = self.load(f"{payload}\nSWEEP_Rr=1.0\n")
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("invalid BASE_CONFIG", result.stderr)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("ERROR", result.stderr)
                self.assertFalse(self.marker.exists())

    def test_dry_run_rejects_malicious_sweep_without_executing(self) -> None:
        (self.tmp / "default.params").write_text("CaseNo=1000\n")
        sweep = self.tmp / "evil.params"
        sweep.write_text(
            "BASE_CONFIG=default.params\nCASE_START=1000\nCASE_END=1000\n"
            f"touch {self.marker}\nSWEEP_Rr=1.0\n"
        )
        result = subprocess.run(
            ["bash", str(ROOT / "runParameterSweep.sh"), "--dry-run", str(sweep)],
            cwd=self.tmp, capture_output=True, text=True, check=False,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertNotIn("Dry run complete", result.stdout)
        self.assertFalse(self.marker.exists())

    def test_dry_run_still_generates_combinations(self) -> None:
        (self.tmp / "default.params").write_text("CaseNo=1000\nRr=1.0\n")
        sweep = self.tmp / "ok.params"
        sweep.write_text(
            "BASE_CONFIG=default.params\nCASE_START=1000\nCASE_END=1003\n"
            "SWEEP_Rr=1.0,2.0\nSWEEP_OhOut=0.01,0.02\n"
        )
        result = subprocess.run(
            ["bash", str(ROOT / "runParameterSweep.sh"), "--dry-run", str(sweep)],
            cwd=self.tmp, capture_output=True, text=True, check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Generated 4 parameter combinations", result.stdout)
        self.assertIn("Dry run complete", result.stdout)

    def test_unreadable_sweep_file_fails(self) -> None:
        sweep = self.tmp / "sweep.params"
        sweep.write_text("BASE_CONFIG=default.params\nSWEEP_Rr=1.0\n")
        sweep.chmod(0)
        self.addCleanup(sweep.chmod, 0o600)
        if __import__("os").access(sweep, __import__("os").R_OK):
            self.skipTest("running with privileges that ignore file modes")
        result = bash(f'source "{PARSE_PARAMS}"; load_sweep_file "{sweep}"', self.tmp)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("not readable", result.stderr)

    def test_generators_keep_values_and_allocate_one_case_number(self) -> None:
        # Base file with a second, differently spaced CaseNo assignment.
        # Second, differently spaced CaseNo and Rr assignments (the reader keeps
        # the last one), and a final line with no newline.
        (self.tmp / "default.params").write_text(
            "CaseNo=1000\nRr=1.0\nCaseNo = 1000\n  Rr = 9.0\nMAXlevel=12"
        )
        (self.tmp / "sweep.params").write_text(
            "BASE_CONFIG=default.params\nCASE_START=1000\nCASE_END=1007\n"
            "SWEEP_Rr=1.0,2.0\nSWEEP_OhOut=0.01,0.02\nSWEEP_zWall=0.05,0.1\n"
        )
        # Every launcher defines the same generate_combinations; extract and
        # run each one against the data parser, then read the cases back.
        for name in LAUNCHERS:
            with self.subTest(launcher=name):
                text = (ROOT / name).read_text()
                start = text.index("generate_combinations() {")
                end = text.index("\n}\n", start) + 3
                script = (
                    f'set -e; source "{PARSE_PARAMS}"; load_sweep_file sweep.params; '
                    'TEMP_DIR=$(mktemp -d); trap \'rm -rf "$TEMP_DIR"\' EXIT; '
                    'CASE_NUM=$CASE_START; COMBINATION_COUNT=0; DRY_RUN=0; VERBOSE=0; '
                    + text[start:end]
                    + '\ngenerate_combinations 0\n'
                    'for f in "$TEMP_DIR"/*.params; do parse_param_file "$f"; '
                    'echo "ROW $(get_param CaseNo) $(get_param Rr) $(get_param OhOut) '
                    '$(get_param zWall) $(get_param MAXlevel)"; done'
                )
                result = bash(script, self.tmp)
                self.assertEqual(result.returncode, 0, result.stderr)
                rows = [r[4:] for r in result.stdout.splitlines() if r.startswith("ROW ")]
                expected = [
                    f"{1000 + i} {rr} {oh} {zw} 12"
                    for i, (rr, oh, zw) in enumerate(
                        (rr, oh, zw)
                        for rr in ("1.0", "2.0")
                        for oh in ("0.01", "0.02")
                        for zw in ("0.05", "0.1")
                    )
                ]
                self.assertEqual(rows, expected, result.stdout)

    def test_set_case_param_keeps_mode_and_other_parameters(self) -> None:
        case = self.tmp / "case.params"
        # A NUL in a comment must not make the rewrite drop other parameters.
        case.write_bytes(b"# note\x00\nMAXlevel=12\nRr=1.0\n  Rr = 3.0\nOhOut=0.01")
        case.chmod(0o600)
        result = bash(
            f'umask 022; source "{PARSE_PARAMS}"; set_case_param "{case}" Rr 2.0 && '
            f'parse_param_file "{case}" && echo "$(get_param MAXlevel) $(get_param Rr) $(get_param OhOut)"',
            self.tmp,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.strip(), "12 2.0 0.01")
        self.assertEqual(case.stat().st_mode & 0o777, 0o600)
        self.assertFalse((self.tmp / "case.params.bak").exists())

    def test_library_generators_report_copy_failure(self) -> None:
        (self.tmp / "base.params").write_text("Rr=1.0\n")
        sweep = self.tmp / "s.params"
        sweep.write_text(
            "BASE_CONFIG=base.params\nCASE_START=1000\nCASE_END=1001\nSWEEP_Rr=1.0,2.0\n"
        )
        failing_cp = "cp() { return 1; }; "
        calls = {
            "generate_sweep_cases": f'generate_sweep_cases "{sweep}"',
            "generate_sweep_combinations": (
                f'extract_sweep_variables "{sweep}" && setup_sweep_temp_dir && '
                "generate_sweep_combinations"
            ),
        }
        for name, call in calls.items():
            with self.subTest(generator=name):
                result = bash(
                    f'source "{PARSE_PARAMS}"; source "{SWEEP_UTILS}"; {failing_cp}{call}',
                    self.tmp,
                )
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("ERROR", result.stderr)

    def test_generate_sweep_cases_renders_output_template(self) -> None:
        (self.tmp / "base.params").write_text("Rr=1.0\n")
        sweep = self.tmp / "s.params"
        sweep.write_text(
            "BASE_CONFIG=base.params\nOUTPUT_TEMPLATE=out/{Rr}/{Oh}\n"
            "SWEEP_Rr=1.5\nSWEEP_Oh=0.02\n"
        )
        result = bash(
            f'source "{PARSE_PARAMS}"; d=$(generate_sweep_cases "{sweep}") && '
            'grep "^output_dir=" "$d"/case_0000.params && rm -rf "$d"',
            self.tmp,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.strip(), "output_dir=out/1.5/0.02")

    def test_sweep_utils_and_generate_sweep_cases_use_data_parser(self) -> None:
        (self.tmp / "base.params").write_text("Rr=1.0\n")
        sweep = self.tmp / "s.params"
        sweep.write_text(
            "BASE_CONFIG=base.params\nCASE_START=1000\nCASE_END=1001\nSWEEP_Rr=1.0,2.0\n"
        )
        result = bash(
            f'source "{PARSE_PARAMS}"; source "{SWEEP_UTILS}"; '
            f'extract_sweep_variables "{sweep}" && echo "${{SWEEP_VARS[*]}}=${{SWEEP_VALUES[*]}}"; '
            f'd=$(generate_sweep_cases "{sweep}") && ls "$d" | wc -l && rm -rf "$d"',
            self.tmp,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.split(), ["Rr=1.0,2.0", "2"])

        sweep.write_text(f"BASE_CONFIG=base.params\nSWEEP_Rr=$(touch {self.marker})\n")
        for call in ("extract_sweep_variables", "generate_sweep_cases"):
            result = bash(
                f'source "{PARSE_PARAMS}"; source "{SWEEP_UTILS}"; {call} "{sweep}"',
                self.tmp,
            )
            self.assertNotEqual(result.returncode, 0, call)
            self.assertFalse(self.marker.exists(), call)


if __name__ == "__main__":
    unittest.main()
