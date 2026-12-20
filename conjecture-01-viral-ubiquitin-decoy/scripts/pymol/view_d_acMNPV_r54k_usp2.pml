# View D (Bonus): Experimental 2.1 A X-ray structure of AcMNPV v-Ub (R54K) bound to human USP2 (PDB 9WG9)
# highlighting K54 projecting 9.13 A cleanly into solvent (50.3 A^2 NZ SASA) away from the DUB interface,
# compatible with DUB-resistant K54 polyubiquitin chain assembly (Negi et al. 2020).
# Run headless: nice -n 15 pymol -cq view_d_acMNPV_r54k_usp2.pml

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
set sphere_scale, 0.42

# Locked palette
set_color fig_teal,       [0.0392, 0.5412, 0.4627]
set_color fig_vermilion,  [0.7843, 0.3216, 0.1569]
set_color fig_indigo,     [0.2980, 0.3569, 0.5490]
set_color fig_charcoal,   [0.2431, 0.2745, 0.3137]
set_color fig_slate,      [0.6824, 0.7098, 0.7373]

load ../../cache/pdb/9WG9.pdb, usp2_vub
remove hydro
remove resn HOH

create usp2, usp2_vub and chain A and polymer.protein
create vub,  usp2_vub and chain B and polymer.protein
delete usp2_vub

# Separate sidechain objects so v-Ub ribbon stays pure teal!
create vub_lys, vub and resi 6+11+27+29+33+48+63
create vub_k54, vub and resi 54

python
import numpy as np
from pymol import cmd

def mean_xyz(sel):
    pts = []
    cmd.iterate_state(1, sel, "pts.append((x,y,z))", space={"pts": pts})
    return np.mean(pts, axis=0)

c_dub = mean_xyz("usp2 and name CA")
c_vub = mean_xyz("vub and name CA")
c_k54 = mean_xyz("vub and resi 54 and name NZ")
c_g75 = mean_xyz("vub and resi 75 and name CA")
center = 0.35 * c_dub + 0.65 * c_vub

x_ax = c_k54 - c_dub
x_ax /= np.linalg.norm(x_ax)
y_raw = c_vub - c_g75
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

# USP2 on left in matte slate cartoon + soft surface
show cartoon, usp2
color fig_slate, usp2
show surface, usp2
set transparency, 0.68, usp2

# AcMNPV v-Ub in pure crisp teal cartoon
show cartoon, vub
color fig_teal, vub

# Canonical lysines in indigo (sticks + K48/K63 NZ spheres)
show sticks, vub_lys and (sidechain or name CA)
color fig_indigo, vub_lys
show spheres, vub_lys and resi 48+63 and name NZ
color fig_indigo, vub_lys and resi 48+63 and name NZ

# Viral R54K (K54) in bold vermilion sticks + NZ sphere
show sticks, vub_k54 and (sidechain or name CA)
color fig_vermilion, vub_k54
show spheres, vub_k54 and name NZ
color fig_vermilion, vub_k54 and name NZ

# USP2 catalytic Cys276 in charcoal sticks
show sticks, usp2 and resi 276 and (sidechain or name CA)
color fig_charcoal, usp2 and resi 276 and elem C
util.cnc usp2 and resi 276

reset
turn y, -18
turn x, 10
zoom vub or (usp2 within 8 of vub), buffer=1.8, complete=1

png ../../figures/pymol/view_d_acMNPV_r54k_usp2.png, width=1600, height=1400, dpi=300, ray=1
save ../../figures/pymol/view_d_acMNPV_r54k_usp2.pse

python
import json, numpy as np
from pymol import cmd

W, H = 1600, 1400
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
    "K54_R54K": proj("vub_k54 and name NZ"),
    "K48":      proj("vub_lys and resi 48 and name NZ"),
    "K63":      proj("vub_lys and resi 63 and name NZ"),
    "Cys276":   proj("usp2 and resi 276 and name SG"),
    "USP2":     proj("usp2 and resi 280-320 and name CA"),
}
with open("../../figures/pymol/view_d_acMNPV_r54k_usp2_anchors.json", "w") as f:
    json.dump(anchors, f, indent=2)
print("View D anchors:", anchors)
python end
quit
