# View C: Zoomed atomic close-up of the Uba1 E1 adenylation channel & crossover loop
# (PDB 4II3, 2.90 A, S. pombe Uba1-Ub-ATP/Mg2+) with superposed Marseilleviridae dGG (V9SDB1, Q49S).
# Contrasts C-terminally truncated G75-G76 (G76.O 3.12 A / G76.C 3.67 A from ATP alpha-P) vs truncated R74* (8.56 A short)
# and Q49S truncation of Q49 (alters Ile901 pocket & DUB H-bonds) + Q40 at the crossover loop.
# Run headless: nice -n 15 pymol -cq view_c_e1_channel_q49s_dgg.pml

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
set stick_radius, 0.18
set sphere_scale, 0.48
set dash_gap, 0.30
set dash_length, 0.22
set dash_radius, 0.075
set dash_round_ends, 1

# Locked palette
set_color fig_teal,       [0.0392, 0.5412, 0.4627]
set_color fig_teal_lt,    [0.5098, 0.7686, 0.7255]
set_color fig_vermilion,  [0.7843, 0.3216, 0.1569]
set_color fig_indigo,     [0.2980, 0.3569, 0.5490]
set_color fig_charcoal,   [0.2431, 0.2745, 0.3137]
set_color fig_slate,      [0.6824, 0.7098, 0.7373]
set_color fig_dash,       [0.18,   0.18,   0.18]

load ../../cache/pdb/4II3.pdb, e1_raw
load ../../cache/alphafold/BFVD_V9SDB1.pdb, dgg

remove hydro
remove resn HOH

# Cleanly cropped E1 adenylation pocket + crossover loop (575-591, no clipped upper thread!) + Q49 AAD helix (890-914)
create e1_chan, e1_raw and chain A and resi 434-448+534-591+890-914
create atp_lig, e1_raw and chain A and resn ATP and resi 1103
create mg_ion,  e1_raw and chain A and resn MG and resi 1101
create ub_wt,   e1_raw and chain B
delete e1_raw

super dgg and resi 2-70 and name CA, ub_wt and resi 2-70 and name CA

# Orient cleanly so BOTH Q49S--Ile901 (front-bottom-left) AND R74*-G75-G76 -> ATP*Mg2+ (right) AND crossover loop (top) are 100% unobstructed!
python
import numpy as np
from pymol import cmd

def mean_xyz(sel):
    pts = []
    cmd.iterate_state(1, sel, "pts.append((x,y,z))", space={"pts": pts})
    return np.mean(pts, axis=0)

c_ub  = mean_xyz("ub_wt and resi 44+48+49+70 and name CA")
c_atp = mean_xyz("atp_lig and name PA+PB+PG")
c_xov = mean_xyz("e1_chan and resi 582-588 and name CA")
center = 0.45 * mean_xyz("ub_wt and resi 49+72-76 and name CA") + 0.55 * mean_xyz("ub_wt and resi 74-76 and name CA")

x_ax = c_atp - c_ub
x_ax /= np.linalg.norm(x_ax)
y_raw = c_xov - center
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

# E1 adenylation channel & crossover loop: matte slate cartoon (subtle transparency)
show cartoon, e1_chan
color fig_slate, e1_chan
set cartoon_transparency, 0.25, e1_chan
color fig_charcoal, e1_chan and resi 578-590
set cartoon_transparency, 0.08, e1_chan and resi 578-590

# Key E1 contacting sidechains (charcoal sticks): Gln583, Asp584, Pro585, Ser898, Ile901
select e1_key, e1_chan and resi 583+584+585+898+901 and (sidechain or name CA)
show sticks, e1_key
color fig_charcoal, e1_key and elem C
util.cnc e1_key

# ATP and catalytic Mg2+
show sticks, atp_lig
color fig_charcoal, atp_lig and elem C
util.cnc atp_lig
show spheres, mg_ion
color fig_indigo, mg_ion

# Ub core (1-74): clean teal cartoon (slightly more transparent on upper sheets so Q49S/Q40 pop!)
show cartoon, ub_wt and resi 1-74
color fig_teal, ub_wt and resi 1-74
set cartoon_transparency, 0.22, ub_wt and resi 1-74

# Last retained tail anchors R72 & R74 in teal
select ub_r72_r74, ub_wt and resi 72+74 and (sidechain or name CA+C+O)
show sticks, ub_r72_r74
color fig_teal, ub_r72_r74 and elem C
util.cnc ub_r72_r74

# C-terminally truncated G75-G76 (absent in dGG) as bold VERMILION sticks + ribbon
show cartoon, ub_wt and resi 74-76
color fig_vermilion, ub_wt and resi 75-76
show sticks, ub_wt and resi 75-76
color fig_vermilion, ub_wt and resi 75-76 and elem C
util.cnc ub_wt and resi 75-76

# Q49 (WT translucent ghost) vs S49 (Tunisvirus Q49S bold vermilion) + Q40 (vermilion)
show sticks, ub_wt and resi 49 and (sidechain or name CA)
color fig_teal_lt, ub_wt and resi 49 and elem C
set stick_transparency, 0.55, ub_wt and resi 49
util.cnc ub_wt and resi 49

show sticks, dgg and resi 49 and (sidechain or name CA)
color fig_vermilion, dgg and resi 49 and elem C
util.cnc dgg and resi 49

show sticks, ub_wt and resi 40 and (sidechain or name CA)
color fig_vermilion, ub_wt and resi 40 and elem C
util.cnc ub_wt and resi 40

# Exact distance dashes: G76.O -> ATP.PA (3.12 A), R74.C -> ATP.PA (8.56 A gap), Q49.CG -> Ile901.CD1 (3.23 A)
distance d_g76_atp, ub_wt and resi 76 and name O, atp_lig and name PA
distance d_r74_atp, ub_wt and resi 74 and name C, atp_lig and name PA
distance d_q49_ile, ub_wt and resi 49 and name CG, e1_chan and resi 901 and name CD1
hide labels, d_*
color fig_dash, d_g76_atp
color fig_vermilion, d_r74_atp
color fig_dash, d_q49_ile

# Tilt slightly downward/front so Q49S--Ile901 at bottom-left is completely unobstructed alongside R74-G75-G76 -> ATP!
reset
turn x, -38
turn y, 16
zoom (ub_wt and resi 40+49+72-76) or atp_lig or (e1_chan and resi 583-586+898-902), buffer=3.2, complete=1

png ../../figures/pymol/view_c_e1_channel_q49s_dgg.png, width=1800, height=1450, dpi=300, ray=1
save ../../figures/pymol/view_c_e1_channel_q49s_dgg.pse

python
import json, numpy as np
from pymol import cmd

W, H = 1800, 1450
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
    "ATP_PA":      proj("atp_lig and name PA"),
    "Mg2":         proj("mg_ion"),
    "G76":         proj("ub_wt and resi 76 and name C"),
    "G75":         proj("ub_wt and resi 75 and name CA"),
    "R74":         proj("ub_wt and resi 74 and name C"),
    "R72":         proj("ub_wt and resi 72 and name CZ"),
    "Q40":         proj("ub_wt and resi 40 and name CD"),
    "S49_Q49S":    proj("dgg and resi 49 and name OG"),
    "Q49_WT":      proj("ub_wt and resi 49 and name NE2"),
    "E1_Ile901":   proj("e1_chan and resi 901 and name CD1"),
    "E1_Xover":    proj("e1_chan and resi 584 and name CA"),
}
with open("../../figures/pymol/view_c_e1_channel_q49s_dgg_anchors.json", "w") as f:
    json.dump(anchors, f, indent=2)
print("View C anchors:", anchors)
python end
quit
