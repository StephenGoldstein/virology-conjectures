# View B: All 7 conserved lysines (K6-K63, indigo) of Marseilleviridae dGG (Tunisvirus V9SDB1)
# docked onto Human Rpn13 Pru (5V1Y, 1.42 A X-ray; 0.43 A Ca RMSD, 0 clashes), showing
# steric clearance of K63/K11/K33/K29 (12-20 A) vs rim K6/K48 (4.4-7.6 A) and free R74* C-terminus.
# Run headless: nice -n 15 pymol -cq view_b_seven_lysines_rpn13.pml

set max_threads, 1
bg_color white
set orthoscopic, 1
set depth_cue, 0
set ray_shadows, 0
set ray_opaque_background, 1
set antialias, 2
set ambient, 0.42
set direct, 0.58
set spec_reflect, 0.10
set spec_power, 40
set cartoon_smooth_loops, 1
set cartoon_fancy_helices, 1
set cartoon_flat_sheets, 1
set surface_quality, 1
set stick_radius, 0.18
set sphere_scale, 0.40

# Locked palette
set_color fig_teal,       [0.0392, 0.5412, 0.4627]
set_color fig_vermilion,  [0.7843, 0.3216, 0.1569]
set_color fig_indigo,     [0.2980, 0.3569, 0.5490]
set_color fig_charcoal,   [0.2431, 0.2745, 0.3137]
set_color fig_slate,      [0.6824, 0.7098, 0.7373]
set_color fig_gray_lt,    [0.84,   0.86,   0.88]

load ../../cache/pdb/5V1Y.pdb, rpn_raw
load ../../cache/alphafold/BFVD_V9SDB1.pdb, dgg

remove hydro
remove resn HOH

create rpn13, rpn_raw and chain B
create ub_5v1y, rpn_raw and chain D
delete rpn_raw

super dgg and resi 2-70 and name CA, ub_5v1y and resi 2-70 and name CA
delete ub_5v1y

# Separate object for lysine sidechains so backbone cartoon stays pure light-gray/teal!
create dgg_lys, dgg and resi 6+11+27+29+33+48+63

python
import numpy as np
from pymol import cmd

def mean_xyz(sel):
    pts = []
    cmd.iterate_state(1, sel, "pts.append((x,y,z))", space={"pts": pts})
    return np.mean(pts, axis=0)

c_rpn = mean_xyz("rpn13 and name CA")
c_dgg = mean_xyz("dgg and name CA")
c_k63 = mean_xyz("dgg and resi 63 and name CA")
c_k11 = mean_xyz("dgg and resi 11 and name CA")
center = 0.45 * c_rpn + 0.55 * c_dgg

x_ax = c_dgg - c_rpn
x_ax /= np.linalg.norm(x_ax)
y_raw = c_k11 - c_k63
y_ax = y_raw - np.dot(y_raw, x_ax) * x_ax
y_ax /= np.linalg.norm(y_ax)
z_ax = np.cross(x_ax, y_ax)

R = np.vstack([x_ax, y_ax, z_ax])
M = np.eye(4)
M[:3, :3] = R
M[:3, 3] = -R @ center
cmd.transform_selection("all", M.flatten().tolist(), homogenous=1)
python end

hide everything, all

# Rpn13 Pru on left (matte slate cartoon + soft translucent surface)
show cartoon, rpn13
color fig_slate, rpn13
show surface, rpn13
set transparency, 0.66, rpn13

# dGG cartoon on right: clean light gray with strictly conserved I44/Rpn13 contact patch in TEAL
show cartoon, dgg
color fig_gray_lt, dgg
select rpn_patch, dgg and resi 8+42+44+46+47+68+70
color fig_teal, rpn_patch
show sticks, dgg and resi 8+42+44+68+70 and (sidechain or name CA)
color fig_teal, dgg and resi 8+42+44+68+70 and elem C
util.cnc dgg and resi 8+42+44+68+70

# All 7 CONSERVED LYSINES (K6, K11, K27, K29, K33, K48, K63) as bold INDIGO sticks + NZ amine spheres!
show sticks, dgg_lys and (sidechain or name CA)
color fig_indigo, dgg_lys
show spheres, dgg_lys and name NZ
color fig_indigo, dgg_lys and name NZ

# Highlight Q49S and terminal R74* (dGG C-terminus) in VERMILION
select cterm_q49, dgg and resi 49+74 and (sidechain or name CA+C+O+OXT)
show sticks, cterm_q49
color fig_vermilion, dgg and resi 49+74
util.cnc cterm_q49

# Adjusted slight angle so all 7 lysines (incl. K29 vs K33) are clearly separated in 2D!
reset
turn y, -16
turn x, 24
zoom rpn13 or dgg, buffer=1.8, complete=1

png ../../figures/pymol/view_b_seven_lysines_rpn13.png, width=1800, height=1500, dpi=300, ray=1
save ../../figures/pymol/view_b_seven_lysines_rpn13.pse

python
import json, numpy as np
from pymol import cmd

W, H = 1800, 1500
view = cmd.get_view()
rot = np.array(view[0:9]).reshape(3, 3)
cam_pos = np.array(view[9:12])
origin = np.array(view[12:15])
fov = float(cmd.get("field_of_view"))
half_h = abs(cam_pos[2]) * np.tan(np.deg2rad(fov / 2.0))
half_w = half_h * (W / H)

def proj(sel):
    pts = []
    cmd.iterate_state(1, sel, "pts.append((x,y,z))", space={"pts": pts})
    p = np.mean(pts, axis=0)
    pc = (p - origin) @ rot + cam_pos
    return [round(float(0.5 + pc[0] / (2.0 * half_w)), 4),
            round(float(0.5 + pc[1] / (2.0 * half_h)), 4)]

anchors = {
    "K6":    proj("dgg_lys and resi 6 and name NZ"),
    "K11":   proj("dgg_lys and resi 11 and name NZ"),
    "K27":   proj("dgg_lys and resi 27 and name NZ"),
    "K29":   proj("dgg_lys and resi 29 and name NZ"),
    "K33":   proj("dgg_lys and resi 33 and name NZ"),
    "K48":   proj("dgg_lys and resi 48 and name NZ"),
    "K63":   proj("dgg_lys and resi 63 and name NZ"),
    "M1":    proj("dgg and resi 1 and name N"),
    "S49":   proj("dgg and resi 49 and name OG"),
    "R74":   proj("dgg and resi 74 and name CZ"),
    "I44":   proj("dgg and resi 44 and name CD1"),
    "Rpn13": proj("rpn13 and resi 50-90 and name CA"),
}
with open("../../figures/pymol/view_b_seven_lysines_rpn13_anchors.json", "w") as f:
    json.dump(anchors, f, indent=2)
print("View B anchors:", anchors)
python end
quit
