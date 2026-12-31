"""Exercise the gtf2event CLI with both inherited and initialized workers."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "src" / "gtf2event.py"

# Different genes avoid overlapping event identities. Each structure has two
# isoforms and is repeated on both strands; all eight event types are nonempty.
STRUCTURES = {
    "SE": [[(100, 200), (300, 350), (500, 600)], [(100, 200), (500, 600)]],
    "FIVE": [[(100, 200), (500, 600)], [(100, 250), (500, 600)]],
    "THREE": [[(100, 200), (500, 600)], [(100, 200), (450, 600)]],
    "MXE": [[(100, 200), (300, 350), (700, 800)], [(100, 200), (500, 550), (700, 800)]],
    "RI": [[(100, 200), (500, 600)], [(100, 600)]],
    "MSE": [[(100, 200), (300, 350), (500, 550), (700, 800)], [(100, 200), (700, 800)]],
    "AFE": [[(100, 200), (500, 600)], [(300, 400), (500, 600)]],
    "ALE": [[(100, 200), (300, 400)], [(100, 200), (500, 600)]],
}


def write_gtf(path):
    rows = []
    for i, (event, transcripts) in enumerate(STRUCTURES.items()):
        for j, strand in enumerate(("+", "-")):
            base = (2 * i + j + 1) * 10000
            gene = f"{event}_{j}"
            for k, exons in enumerate(transcripts):
                for start, end in exons:
                    attributes = f'gene_id "{gene}"; transcript_id "{gene}_{k}"; gene_name "{gene}";'
                    rows.append(f"chr1\tsynthetic\texon\t{base + start}\t{base + end}\t.\t{strand}\t.\t{attributes}")
    path.write_text("\n".join(rows) + "\n")


class TestGtf2EventMultiprocessing(unittest.TestCase):
    def test_native_and_spawn_produce_identical_events(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gtf = root / "annotation.gtf"
            write_gtf(gtf)
            # A guarded script selects spawn in a fresh interpreter, including
            # on Linux. The native CLI below exercises the platform default.
            wrapper = root / "run_gtf2event.py"
            wrapper.write_text(
                "import multiprocessing as mp\n"
                "import sys\n"
                f"sys.path.insert(0, {str(SCRIPT.parent)!r})\n"
                "import gtf2event\n"
                "if __name__ == '__main__':\n"
                "    mp.set_start_method(sys.argv.pop(1))\n"
                "    gtf2event.main()\n"
            )
            for reference in (False, True):
                expected = self.run_cli(
                    [sys.executable, str(SCRIPT)], gtf,
                    root / f"native-1-{reference}", 1, reference,
                )
                for event in STRUCTURES:
                    self.assertFalse(expected[event].empty, event)
                for method, workers, command in (
                    ("spawn", 1, [sys.executable, str(wrapper), "spawn"]),
                    ("spawn", 2, [sys.executable, str(wrapper), "spawn"]),
                    ("native", 2, [sys.executable, str(SCRIPT)]),
                ):
                    with self.subTest(reference=reference, method=method, workers=workers):
                        actual = self.run_cli(
                            command, gtf, root / f"{method}-{workers}-{reference}",
                            workers, reference,
                        )
                        for event in STRUCTURES:
                            pd.testing.assert_frame_equal(expected[event], actual[event])

    def run_cli(self, command, gtf, output, workers, reference):
        args = ["-i", str(gtf), "-o", str(output), "-p", str(workers)]
        if reference:
            args += ["-r", str(gtf)]
        result = subprocess.run(
            command + args, capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        return {
            event: pd.read_csv(output / f"EVENT_{event}.txt", sep="\t")
            .sort_values("pos_id").reset_index(drop=True)
            for event in STRUCTURES
        }


if __name__ == "__main__":
    unittest.main()
