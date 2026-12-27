"""Check every point-source path and receiver band with a local NoiseModelling checkout.

Run python3 bench/cnossos.py PATH_TO_NOISEMODELLING. The neighbouring JSON records the
ordered profile names and signed octave gains (dB relative to source power) computed by
NoiseModelling 0e8a0b627be02d0c77a244393ed5265a296d6bf9, AttenuationComputeOutputCnossosTest
TC01–TC28, via computeCnossosAttenuation. LH and LF are the raw per-state gains, ALL_L is
the combined receiver gain. No expected values are passed to the solver.
"""
import json
import math
from pathlib import Path
import subprocess
import sys


def compare(checkout):
    root = Path(__file__).resolve().parents[1]
    profiles = next((checkout / "noisemodelling-pathfinder" / "src").rglob("TC01_Direct.json")).parent
    subprocess.run(["cargo", "build", "--locked", "-p", "physics", "--example", "cnossos"],
                   cwd=root, check=True)
    binary = root / "target/debug/examples/cnossos"
    cases = json.loads(Path(__file__).with_suffix(".json").read_text())
    count, worst = 0, 0.0
    for case in cases:
        files = [profiles / (name + ".json") for name in case["profiles"]]
        text = subprocess.check_output([binary, *files], text=True)
        actual = {}
        for line in text.splitlines():
            path, metric, bands = line.split(",", 2)
            if metric in ("LH", "LF", "L"):
                key = path + "_" + metric
                if key in actual:
                    raise ValueError(f"Duplicate {key} in {files[0].stem}")
                actual[key] = json.loads(bands)
        if actual.keys() != case["gains"].keys():
            raise ValueError(f"{files[0].stem} path mismatch: {actual.keys() ^ case['gains'].keys()}")
        for key, expected in case["gains"].items():
            for band, (x, y) in enumerate(zip(actual[key], expected, strict=True)):
                error = abs(x - y)
                if not math.isfinite(error) or error > 0.1:
                    raise ValueError(f"{files[0].stem} {key} band {band}: {x} vs {y} dB")
                count += 1
                worst = max(error, worst)
    print(f"{len(cases)} cases, {count} band levels, largest error {worst:.6f} dB")


if __name__ == "__main__":
    compare(Path(sys.argv[1]).resolve())
