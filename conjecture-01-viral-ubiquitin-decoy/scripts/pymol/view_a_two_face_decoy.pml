# View A: Two-face surface + cartoon view of Marseilleviridae dGG effector (Tunisvirus V9SDB1, Q49S)
# showing the strictly conserved UBD/Rpn13 interface (teal) vs. relaxed E1-exclusive face + Q49S + truncated dGG75-76 (vermilion).
# Run headless: nice -n 15 pymol -cq view_a_two_face_decoy.pml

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
set stick_radius, 0.17
set dash_gap, 0.30
set dash_length, 0.22
set dash_radius, 0.065
set dash_round_ends, 1

# Locked virology-conjectures palette (style/figure_style.py)
set_color fig_teal,       [0.0392, 0.5412, 0.4627]
set_color fig_teal_lt,    [0.5098, 0.7686, 0.7255]
set_color fig_vermilion,  [0.7843, 0.3216, 0.1569]
set_color fig_verm_lt,    [0.9098, 0.6431, 0.5412]
set_color fig_indigo,     [0.2980, 0.3569, 0.5490]
set_color fig_charcoal,   [0.2431, 0.2745, 0.3137]
set_color fig_slate,      [0.4588, 0.4902, 0.5255]
set_color fig_gray_lt,    [0.8745, 0.8902, 0.9059]

load ../../cache/alphafold/BFVD_V9SDB1.pdb, dgg
load ../../cache/pdb/1UBQ.pdb, ubq_ref

remove hydro
remove resn HOH
super ubq_ref and resi 2-70 and name CA, dgg and resi 2-70 and name CA

# Extract ONLY the C-terminally truncated G75-G76 tail (+ R74 anchor) from 1UBQ
create tail_gg, ubq_ref and resi 74-76
delete ubq_ref

# Build clean duplicate object for pure palette-locked translucent surface (prevents util.cnc blue/red bleed onto surface!)
create dgg_surf, dgg

python
import numpy as np
from pymol import cmd

def mean_xyz(sel):
    pts = []
    cmd.iterate_state(1, sel, "pts.append((x,y,z))", space={"pts": pts})
    return np.mean(pts, axis=0)

c_all = mean_xyz("dgg and name CA")
c_ubd = mean_xyz("dgg and resi 8+42+44+46+68+70 and name CA")
c_top = mean_xyz("dgg and resi 8+9+10+11 and name CA")
c_bot = mean_xyz("dgg and resi 72+73+74 and name CA")

z_ax = c_ubd - c_all
z_ax /= np.linalg.norm(z_ax)
y_raw = c_top - c_bot
y_ax = y_raw - np.dot(y_raw, z_ax) * z_ax
y_ax /= np.linalg.norm(y_ax)
x_ax = np.cross(y_ax, z_ax)
x_ax /= np.linalg.norm(x_ax)

R = np.vstack([x_ax, y_ax, z_ax])
M = np.eye(4)
M[:3, :3] = R
M[:3, 3] = -R @ c_all
cmd.transform_selection("all", M.flatten().tolist(), homogenous=1)
python end

hide everything, all

# Pure palette-locked translucent surface on dgg_surf
show surface, dgg_surf
color fig_gray_lt, dgg_surf
color fig_teal, dgg_surf and resi 6+8+9+35+42+44+46+47+48+68+70+71+72+73+74
color fig_vermilion, dgg_surf and resi 10+11+31+32+33+39+40+49+51
set transparency, 0.45, dgg_surf

# Crisp cartoon + key sticks on dgg
show cartoon, dgg
color fig_slate, dgg
color fig_teal, dgg and resi 6+8+9+35+42+44+46+47+48+68+70+71+72+73+74
color fig_vermilion, dgg and resi 10+11+31+32+33+39+40+49+51

select key_ubd_sticks, dgg and resi 8+42+44+68+70+74 and (sidechain or name CA)
show sticks, key_ubd_sticks
color fig_teal, key_ubd_sticks and elem C
util.cnc key_ubd_sticks

select key_e1_sticks, dgg and resi 32+33+39+40+49 and (sidechain or name CA)
show sticks, key_e1_sticks
color fig_vermilion, key_e1_sticks and elem C
util.cnc key_e1_sticks

# Truncated GG75-76 tail from 1UBQ (ghost translucent vermilion sticks + ribbon)
show cartoon, tail_gg
color fig_verm_lt, tail_gg
set cartoon_transparency, 0.30, tail_gg
select gg_only, tail_gg and resi 75-76
show sticks, gg_only
color fig_vermilion, gg_only and elem C
set stick_transparency, 0.25, gg_only
util.cnc gg_only

# View A1: Strictly conserved UBD/Rpn13 binding interface
reset
turn y, 10
turn x, -8
zoom dgg or tail_gg, buffer=1.8, complete=1

png ../../figures/pymol/view_a1_ubd_rpn13_face.png, width=1600, height=1600, dpi=300, ray=1
save ../../figures/pymol/view_a_two_face_decoy.pse

python
import json, numpy as np
from pymol import cmd

def project_anchors(W, H, sel_map):
    view = cmd.get_view()
    rot = np.array(view[0:9]).reshape(3, 3)
    cam_pos = np.array(view[9:12])
    origin = np.array(view[12:15])
    fov = float(cmd.get("field_of_view"))
    half_h = abs(cam_pos[2]) * np.tan(np.deg2rad(fov / 2.0))
    half_w = half_h * (W / H)
    out = {}
    for k, sel in sel_map.items():
        pts = []
        cmd.iterate_state(1, sel, "pts.append((x,y,z))", space={"pts": pts})
        p = np.mean(pts, axis=0)
        pc = (p - origin) @ rot + cam_pos
        out[k] = [round(float(0.5 + pc[0] / (2.0 * half_w)), 4),
                  round(float(0.5 + pc[1] / (2.0 * half_h)), 4)]
    return out

anchors_a1 = project_anchors(1600, 1600, {
    "L8":   "dgg and resi 8 and name CD1",
    "R42":  "dgg and resi 42 and name CZ",
    "I44":  "dgg and resi 44 and name CD1",
    "S49":  "dgg and resi 49 and name OG",
    "H68":  "dgg and resi 68 and name NE2",
    "V70":  "dgg and resi 70 and name CG1",
    "R74":  "dgg and resi 74 and name CZ",
    "G76":  "tail_gg and resi 76 and name CA",
})
with open("../../figures/pymol/view_a1_ubd_rpn13_face_anchors.json", "w") as f:
    json.dump(anchors_a1, f, indent=2)
print("View A1 anchors:", anchors_a1)

# View A2: Rotate directly onto the E1-exclusive relaxed face (center D32/K33/D39/Q40/S49 + dGG75-76!)
# Compute vector from centroid to E1-exclusive face centroid and orient +Z directly onto it!
pts_all, pts_e1, pts_top, pts_bot = [], [], [], []
cmd.iterate_state(1, "dgg and name CA", "pts.append((x,y,z))", space={"pts": pts_all})
cmd.iterate_state(1, "dgg and resi 10+11+31+32+33+39+40 and name CA", "pts.append((x,y,z))", space={"pts": pts_e1})
cmd.iterate_state(1, "dgg and resi 10+11+32+33 and name CA", "pts.append((x,y,z))", space={"pts": pts_top})
cmd.iterate_state(1, "dgg and resi 72+73+74 and name CA", "pts.append((x,y,z))", space={"pts": pts_bot})
c0 = np.mean(pts_all, axis=0)
z2 = np.mean(pts_e1, axis=0) - c0
z2 /= np.linalg.norm(z2)
y2 = np.mean(pts_top, axis=0) - np.mean(pts_bot, axis=0)
y2 = y2 - np.dot(y2, z2) * z2
y2 /= np.linalg.norm(y2)
x2 = np.cross(y2, z2)
x2 /= np.linalg.norm(x2)
R2 = np.vstack([x2, y2, z2])
M2 = np.eye(4)
M2[:3, :3] = R2
M2[:3, 3] = -R2 @ c0
cmd.transform_selection("all", M2.flatten().tolist(), homogenous=1)
cmd.reset()
cmd.turn("y", -10)
cmd.turn("x", 6)
cmd.zoom("dgg or tail_gg", buffer=1.8, complete=1)

cmd.png("../../figures/pymol/view_a2_e1_relaxed_face.png", width=1600, height=1600, dpi=300, ray=1)

anchors_a2 = project_anchors(1600, 1600, {
    "D32":  "dgg and resi 32 and name CG",
    "K33":  "dgg and resi 33 and name NZ",
    "D39":  "dgg and resi 39 and name CG",
    "Q40":  "dgg and resi 40 and name CD",
    "S49":  "dgg and resi 49 and name OG",
    "K11":  "dgg and resi 11 and name NZ",
    "R74":  "dgg and resi 74 and name CZ",
    "G76":  "tail_gg and resi 76 and name CA",
})
with open("../../figures/pymol/view_a2_e1_relaxed_face_anchors.json", "w") as f:
    json.dump(anchors_a2, f, indent=2)
print("View A2 anchors:", anchors_a2)
python end
quit
