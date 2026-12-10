# Program 53: print the exact software versions used by the analysis programs (for the Methods and the reviewer question on reproducibility).
# Run:  py -3.12 53_print_versions.py        (a few seconds; nothing is downloaded or changed)
# Inputs: none.   Output: printed on screen (copy the whole screen text into your notes).
# Check: every line shows a version number; a line saying "not installed" means that package is not on this PC (note which programs you ran with it).
import sys, importlib, platform
print("python", sys.version.split()[0], platform.platform())
for m in ["numpy", "pandas", "scipy", "sklearn", "matplotlib", "Bio", "gemmi", "torch", "transformers", "openpyxl"]:
    try: print(m, importlib.import_module(m).__version__)
    except Exception as e: print(m, "not installed" if isinstance(e, ImportError) else "error: %s" % e)
