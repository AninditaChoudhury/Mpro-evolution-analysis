# Step 0: check that your PC has everything the pipeline needs. Run once, first.
# Usage: py step0_setup_check.py [path-to-iqtree2.exe]
import sys, importlib, subprocess, shutil, platform
print("Python", platform.python_version(), "(3.9 to 3.12 recommended)")
need = {"numpy": "numpy", "pandas": "pandas", "scipy": "scipy", "matplotlib": "matplotlib", "openpyxl": "openpyxl", "requests": "requests", "Bio": "biopython", "gemmi": "gemmi",
        "sklearn": "scikit-learn", "torch": "torch", "transformers": "transformers"}
missing = []
for mod, pipname in need.items():
    try: importlib.import_module(mod); print("ok     ", pipname)
    except Exception: print("MISSING", pipname); missing.append(pipname)
if missing: print("\nInstall with:\n  py -m pip install " + " ".join(missing))
iq = sys.argv[1] if len(sys.argv) > 1 else "iqtree2"
p = shutil.which(iq) or (iq if __import__("os").path.exists(iq) else None)
print("IQ-TREE:", p or "NOT FOUND (download from https://iqtree.github.io/ , unzip, and pass the full path to iqtree2.exe)")
if p:
    try: print(subprocess.run([p, "--version"], capture_output=True, text=True).stdout.splitlines()[0])
    except Exception as e: print("could not run IQ-TREE:", e)
import os; print("Free disk space in this folder: %.1f GB (need about 15 GB: ~2.6 GB per ESM model and PDB files)" % (shutil.disk_usage(".").free / 1e9))
