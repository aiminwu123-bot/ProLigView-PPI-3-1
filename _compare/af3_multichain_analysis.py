# -*- coding: utf-8 -*-
"""
AlphaFold3 多链复合物预测结果 —— PyMOL 标准化分析流程（通用版，自动识别链数）
================================================================
与双链版的区别：不再需要手动指定 CHAIN_A / CHAIN_B，
脚本会自动读取结构中实际存在的所有链，逐一拆分，
并对所有"两两组合"的链对分别做界面/相互作用力分析。

用法：
  pymol -cq af3_multichain_analysis.py -- <输入文件> [输出目录]
例如：
  pymol -cq af3_multichain_analysis.py -- model_0.cif results_run1

如果只想分析其中某几条链（而不是全部两两组合），
在下方"用户参数"里把 ONLY_CHAINS 改成想要的链列表即可，例如 ["A", "C"]。
"""

import os
import sys
import itertools
import numpy as np
from pymol import cmd

# ========================= 1. 用户参数 =========================
argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []

INPUT_FILE = argv[0] if len(argv) > 0 else "model.cif"
OUTDIR = argv[1] if len(argv) > 1 else "af3_analysis_output"

ONLY_CHAINS = None   # 例如 ["A", "B"]，None 表示自动识别全部链

INTERFACE_CUTOFF = 5.0
POLAR_CUTOFF = 3.5
SALT_BRIDGE_CUTOFF = 4.0
HYDROPHOBIC_CUTOFF = 4.5
DISULFIDE_CUTOFF = 2.5

IMG_W, IMG_H, IMG_DPI = 1800, 1400, 300

# 链配色板（不够用时会自动循环复用）
CHAIN_PALETTE = [
    "skyblue", "salmon", "palegreen", "lightorange", "violet",
    "paleyellow", "lightblue", "deepsalmon", "limegreen", "lightpink",
    "brown", "grey70", "yelloworange", "aquamarine", "wheat",
]

os.makedirs(OUTDIR, exist_ok=True)


def outpath(*parts):
    p = os.path.join(OUTDIR, *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


# ========================= 2. 载入与预处理 =========================
cmd.reinitialize()
cmd.load(INPUT_FILE, "complex")
cmd.remove("solvent")
cmd.remove("not alt ''+A")
cmd.alter("complex", "alt=''")

cmd.bg_color("white")
cmd.set("ray_opaque_background", 0)
cmd.set("antialias", 2)
cmd.set("ray_trace_mode", 1)
cmd.set("ray_shadows", 0)
cmd.set("specular", 0)
cmd.set("depth_cue", 0)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("dash_gap", 0.3)
cmd.set("dash_radius", 0.08)

# ========================= 3. 自动识别链 & 拆分 =========================
all_chains = cmd.get_chains("complex")
if ONLY_CHAINS:
    chains = [c for c in ONLY_CHAINS if c in all_chains]
    missing = [c for c in ONLY_CHAINS if c not in all_chains]
    if missing:
        print(f"[警告] 指定链 {missing} 在结构中不存在，已忽略")
else:
    chains = all_chains

if len(chains) < 2:
    print(f"[错误] 结构中只识别到 {len(chains)} 条链 ({chains})，无法做界面分析，脚本终止。")
    sys.exit(1)

print(f"[信息] 结构中共识别到 {len(all_chains)} 条链: {all_chains}")
print(f"[信息] 本次分析使用链: {chains}")

chain_color = {}
for i, c in enumerate(chains):
    color = CHAIN_PALETTE[i % len(CHAIN_PALETTE)]
    chain_color[c] = color
    cmd.create(f"chain_{c}", f"complex and chain {c}")
    n_res = cmd.count_atoms(f"chain_{c} and name CA")
    print(f"    链 {c}: {n_res} 个残基, 配色 = {color}")

# ========================= 4. 全链总览图（按链配色 + pLDDT） =========================
cmd.hide("everything")
cmd.show("cartoon", "complex")
for c in chains:
    cmd.color(chain_color[c], f"complex and chain {c}")
cmd.util.cnc("complex")
cmd.orient("complex")
cmd.zoom("complex", 5)
cmd.ray(IMG_W, IMG_H)
cmd.png(outpath("01_all_chains_color.png"), dpi=IMG_DPI)

cmd.create("plddt_view", "complex")
cmd.hide("everything", "plddt_view")
cmd.show("cartoon", "plddt_view")
cmd.color("0x0053D6", "plddt_view and b > 90")
cmd.color("0x65CBF3", "plddt_view and b > 70 and b <= 90")
cmd.color("0xFFDB13", "plddt_view and b > 50 and b <= 70")
cmd.color("0xFF7D45", "plddt_view and b <= 50")
cmd.orient("plddt_view")
cmd.zoom("plddt_view", 5)
cmd.ray(IMG_W, IMG_H)
cmd.png(outpath("02_plddt_confidence.png"), dpi=IMG_DPI)
cmd.delete("plddt_view")

# ========================= 5. 相互作用力工具函数 =========================
def get_atoms_coords(sele):
    model = cmd.get_model(sele)
    info = [(a.chain, a.resi, a.resn, a.name) for a in model.atom]
    coords = np.array([a.coord for a in model.atom]) if model.atom else np.zeros((0, 3))
    return info, coords


def report_contacts(sele1, sele2, cutoff, fname, label):
    info1, c1 = get_atoms_coords(sele1)
    info2, c2 = get_atoms_coords(sele2)
    if len(c1) == 0 or len(c2) == 0:
        return 0
    d = np.linalg.norm(c1[:, None, :] - c2[None, :, :], axis=-1)
    idx1, idx2 = np.where(d <= cutoff)
    with open(fname, "w") as f:
        f.write(f"# {label} (距离阈值 <= {cutoff} Å)\n")
        f.write("chainA\tresiA\tresnA\tatomA\tchainB\tresiB\tresnB\tatomB\tdist(Å)\n")
        for i, j in zip(idx1, idx2):
            c1i, r1, n1, a1 = info1[i]
            c2j, r2, n2, a2 = info2[j]
            f.write(f"{c1i}\t{r1}\t{n1}\t{a1}\t{c2j}\t{r2}\t{n2}\t{a2}\t{d[i, j]:.2f}\n")
    return len(idx1)


acidic_sel = "resn ASP+GLU and name OD1+OD2+OE1+OE2"
basic_sel = "resn LYS+ARG+HIS and name NZ+NH1+NH2+NE+ND1+NE2"
hydrophobic_resn = "ALA+VAL+LEU+ILE+MET+PHE+TRP+PRO"

cmd.set("dot_solvent", 1)
cmd.set("dot_density", 3)

# ========================= 6. 两两链对：界面 + 相互作用力 + BSA =========================
pair_summary = []  # 汇总每对链的统计，最后写总表

for cA, cB in itertools.combinations(chains, 2):
    pair_name = f"{cA}_{cB}"
    pdir = f"pair_{pair_name}"
    print(f"\n[处理链对] {cA} - {cB}")

    selA, selB = f"chain_{cA}", f"chain_{cB}"

    # 该链对之间是否有原子距离小于阈值（避免给毫不相邻的链对生成空结果）
    n_close = cmd.count_atoms(f"byres ({selA} within {INTERFACE_CUTOFF} of {selB})")
    if n_close == 0:
        print(f"    链{cA}与链{cB}之间无 {INTERFACE_CUTOFF}Å 内接触，跳过（可能空间上不直接相邻）")
        continue

    cmd.select(f"if_{cA}_{pair_name}", f"byres ({selA} within {INTERFACE_CUTOFF} of {selB})")
    cmd.select(f"if_{cB}_{pair_name}", f"byres ({selB} within {INTERFACE_CUTOFF} of {selA})")
    cmd.select(f"if_all_{pair_name}", f"if_{cA}_{pair_name} or if_{cB}_{pair_name}")

    n_ifA = cmd.count_atoms(f"if_{cA}_{pair_name} and name CA")
    n_ifB = cmd.count_atoms(f"if_{cB}_{pair_name} and name CA")

    # ---- BSA ----
    area_complex = cmd.get_area(f"({selA}) or ({selB})")
    area_A = cmd.get_area(selA)
    area_B = cmd.get_area(selB)
    bsa = area_A + area_B - area_complex

    # ---- 相互作用力 ----
    n_polar = report_contacts(
        f"if_{cA}_{pair_name} and (elem N+O) and not hydro",
        f"if_{cB}_{pair_name} and (elem N+O) and not hydro",
        POLAR_CUTOFF, outpath(pdir, "polar_contacts.txt"), "极性接触")
    n_salt = report_contacts(
        f"if_{cA}_{pair_name} and ({acidic_sel})", f"if_{cB}_{pair_name} and ({basic_sel})",
        SALT_BRIDGE_CUTOFF, outpath(pdir, "salt_bridges_A2B.txt"), "盐桥A2B")
    n_salt2 = report_contacts(
        f"if_{cA}_{pair_name} and ({basic_sel})", f"if_{cB}_{pair_name} and ({acidic_sel})",
        SALT_BRIDGE_CUTOFF, outpath(pdir, "salt_bridges_B2A.txt"), "盐桥B2A")
    n_hydro = report_contacts(
        f"if_{cA}_{pair_name} and resn {hydrophobic_resn} and sidechain",
        f"if_{cB}_{pair_name} and resn {hydrophobic_resn} and sidechain",
        HYDROPHOBIC_CUTOFF, outpath(pdir, "hydrophobic_contacts.txt"), "疏水接触")
    n_ss = report_contacts(
        f"chain_{cA} and resn CYS and name SG", f"chain_{cB} and resn CYS and name SG",
        DISULFIDE_CUTOFF, outpath(pdir, "disulfide_candidates.txt"), "二硫键候选")

    pair_summary.append({
        "pair": pair_name, "n_ifA": n_ifA, "n_ifB": n_ifB, "bsa": bsa,
        "polar": n_polar, "salt": n_salt + n_salt2, "hydro": n_hydro, "ss": n_ss,
    })

    # ---- 出图: 该链对的界面 sticks ----
    cmd.hide("everything")
    cmd.show("cartoon", f"({selA}) or ({selB})")
    cmd.color("grey80", f"({selA}) or ({selB})")
    cmd.color(chain_color[cA], selA)
    cmd.color(chain_color[cB], selB)
    cmd.show("sticks", f"if_all_{pair_name} and not (name c+n+o) and not hydro")
    cmd.color("yellow", f"if_{cA}_{pair_name} and elem C")
    cmd.color("orange", f"if_{cB}_{pair_name} and elem C")
    cmd.orient(f"if_all_{pair_name}")
    cmd.zoom(f"if_all_{pair_name}", 6)
    cmd.ray(IMG_W, IMG_H)
    cmd.png(outpath(pdir, "interface_sticks.png"), dpi=IMG_DPI)

    # 界面残基清单
    for c, tag in [(cA, "A"), (cB, "B")]:
        model = cmd.get_model(f"if_{c}_{pair_name} and name CA")
        with open(outpath(pdir, f"interface_residues_{c}.txt"), "w") as f:
            f.write("chain\tresi\tresn\tplddt(b)\n")
            for a in model.atom:
                f.write(f"{a.chain}\t{a.resi}\t{a.resn}\t{a.b:.1f}\n")

    print(f"    界面残基: {cA}={n_ifA}, {cB}={n_ifB} | BSA={bsa:.1f} Å² | "
          f"极性={n_polar} 盐桥={n_salt+n_salt2} 疏水={n_hydro} 二硫键候选={n_ss}")

# ========================= 7. 总汇总表 + 总图 =========================
with open(outpath("00_summary_all_pairs.txt"), "w") as f:
    f.write(f"结构中链: {all_chains}\n")
    f.write(f"本次分析链: {chains}\n\n")
    f.write("链对\t界面残基数A\t界面残基数B\tBSA(Å²)\t极性接触\t盐桥\t疏水接触\t二硫键候选\n")
    for s in pair_summary:
        f.write(f"{s['pair']}\t{s['n_ifA']}\t{s['n_ifB']}\t{s['bsa']:.1f}\t"
                f"{s['polar']}\t{s['salt']}\t{s['hydro']}\t{s['ss']}\n")
    if not pair_summary:
        f.write("(未发现任何两两相邻的链对，请检查 INTERFACE_CUTOFF 或输入结构)\n")

cmd.hide("everything")
cmd.show("cartoon", "complex")
for c in chains:
    cmd.color(chain_color[c], f"complex and chain {c}")
cmd.orient("complex")
cmd.zoom("complex", 5)
cmd.ray(2000, 1500)
cmd.png(outpath("03_final_summary.png"), dpi=IMG_DPI)

cmd.save(outpath("session.pse"))

print("\n" + "=" * 60)
print(f"[完成] 共识别 {len(chains)} 条链，{len(pair_summary)} 对链存在直接界面接触")
print(f"结果已保存至: {OUTDIR}/")
print("汇总表: 00_summary_all_pairs.txt")
print("=" * 60)
