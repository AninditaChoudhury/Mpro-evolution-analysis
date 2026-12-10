# Program 35: publication-quality 3D cartoon of SARS-CoV-2 Mpro (PDB 6M2Q, chain A) for the graphical abstract.
# Needs PyMOL (open-source: py.exe -3.12 -m pip install pymol-open-source   OR the PyMOL app) and 6M2Q.pdb in the same folder.
# Run:  py.exe -3.12 35_mpro_cartoon_pymol.py          (about 1 minute; ray tracing is done by PyMOL itself, no GPU needed)
# Outputs: mpro_cartoon.png (1800 x 1800, transparent background, ray traced) and mpro_cartoon_markers.png (same view, three coloured balls used only to place the text labels) and mpro_cartoon_view.txt (the camera view used, so the same orientation can be reproduced)
# Check: His41 and Cys145 (red sticks) and Cys117 (blue sticks) are visible; the printed SG-SG distance for Cys117-Cys145 should be about 11.9 angstrom (value for 6M2Q chain A).
# Colours match the figures: His41 and Cys145 red (#c0504d), Cys117 blue (#2a76ad). Sulfur atoms are shown as spheres in the residue colour.
import sys, pymol
from pymol import cmd
pymol.finish_launching(["pymol", "-cq"])
cmd.reinitialize(); cmd.load("6M2Q.pdb", "m")
cmd.remove("not chain A or solvent or hetatm"); cmd.hide("everything")
cmd.set_color("cRED", [0.753, 0.314, 0.302]); cmd.set_color("cBLUE", [0.165, 0.463, 0.678]); cmd.set_color("cGREY", [0.80, 0.82, 0.85])
cmd.dss("m"); cmd.show("cartoon", "m"); cmd.color("cGREY", "m")
cmd.set("cartoon_fancy_helices", 1); cmd.set("cartoon_smooth_loops", 1); cmd.set("cartoon_loop_radius", 0.28); cmd.set("cartoon_oval_length", 1.2); cmd.set("cartoon_flat_sheets", 1)
for resi, col in ((41, "cRED"), (145, "cRED"), (117, "cBLUE")):
    sc = "m and resi %d and not name N+C+O" % resi          # side chain plus CA (so the stick joins the cartoon)
    cmd.show("sticks", sc); cmd.color(col, sc); cmd.color("cGREY", "m and resi %d and name CA" % resi)
    cmd.show("spheres", "m and resi %d and name SG+NE2+ND1" % resi if resi == 41 else "m and resi %d and name SG" % resi)
cmd.set("sphere_scale", 0.5); cmd.set("stick_radius", 0.38)
# distance Cys117 SG - Cys145 SG
d = cmd.distance("d117_145", "m and resi 117 and name SG", "m and resi 145 and name SG")
print("Cys117 SG - Cys145 SG distance (A): %.2f" % d)
cmd.hide("labels", "d117_145"); cmd.set("dash_gap", 0.25); cmd.set("dash_radius", 0.14); cmd.color("black", "d117_145")
cmd.bg_color("white"); cmd.set("ray_opaque_background", 0); cmd.set("ray_shadows", 0); cmd.set("antialias", 2); cmd.set("ray_trace_mode", 1)
cmd.set("ray_trace_gain", 0.0); cmd.set("depth_cue", 0); cmd.set("specular", 0.15); cmd.set("light_count", 2)
cmd.orient("m"); cmd.zoom("byres (m and resi 41+117+145 around 16)", 5); cmd.set("cartoon_transparency", 0.35); cmd.set("orthoscopic", 1)
cmd.png("mpro_cartoon.png", 1800, 1800, dpi=300, ray=1)
# marker image in the SAME view: three coloured balls at the Calpha of His41 (red), Cys145 (green), Cys117 (blue); program 31 reads them to place the text labels
cmd.hide("everything"); cmd.delete("d117_145"); cmd.set("cartoon_transparency", 0)
cmd.set("light_count", 1); cmd.set("ambient", 1.0); cmd.set("direct", 0.0); cmd.set("specular", 0); cmd.set("ray_trace_mode", 0)
for resi, rgb, nm in ((41, [1, 0, 0], "mk41"), (145, [0, 1, 0], "mk145"), (117, [0, 0, 1], "mk117")):
    cmd.set_color(nm, rgb); cmd.show("spheres", "m and resi %d and name CA" % resi); cmd.color(nm, "m and resi %d and name CA" % resi)
cmd.set("sphere_scale", 1.5); cmd.png("mpro_cartoon_markers.png", 1800, 1800, ray=1)
open("mpro_cartoon_view.txt", "w").write(str(cmd.get_view()))
print("wrote mpro_cartoon.png")
