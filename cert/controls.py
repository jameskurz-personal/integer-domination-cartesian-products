"""Negative controls for verify_bhk2_exact.

Usage: python3 controls.py <cert_892.json> [./verify_bhk2_exact]
"""
import copy
import json
import pathlib
import resource
import subprocess
import sys
import tempfile

resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
cert_path = sys.argv[1]
binary = sys.argv[2] if len(sys.argv) > 2 else "./verify_bhk2_exact"
data = json.load(open(cert_path))

with tempfile.TemporaryDirectory(dir=".") as scratch:
    path = pathlib.Path(scratch) / "bad.json"
    for mode in ("coverage", "multiplier", "surplus", "row"):
        v = copy.deepcopy(data)
        _, c = v["boxes"][1]
        if mode == "coverage":
            v["boxes"][0] = v["boxes"][2]
        elif mode == "multiplier":
            c["mu"]["E0"] = "2"
        elif mode == "surplus":
            c["abr"][1][1] = "0"
        elif mode == "row":
            c["abr"][1][1] = "7/8"
        path.write_text(json.dumps(v))
        result = subprocess.run([binary, str(path), "5"], capture_output=True, text=True)
        print(mode, result.returncode, result.stderr.strip())
        assert result.returncode != 0, f"control {mode} unexpectedly passed"
        if mode == "row":
            assert "Unproved 1 side 1" in result.stderr
print("ALL 4 NEGATIVE CONTROLS REJECTED AS EXPECTED")
