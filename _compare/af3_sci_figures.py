# -*- coding: utf-8 -*-
#=============================================================
# AF3 结构一键导出 9 张 SCI 标准图 + 分析报告（修正增强版）
# 运行：pymol -cq af3_sci_figures.py
#       或在 PyMOL GUI 中: run af3_sci_figures.py
# 相对原版修复：
#   [bug] sel/view 非命令 -> cmd.select / cmd.orient+get_view
#   [bug] python变量无法插值进选择式 -> f-string
#   [bug] count_atoms数distance对象 -> cmd.get_raw_distance / find_pairs
#   [bug] #hex颜色 -> 0x hex 或命名色
#   [bug] .tif输出(实际只支持png) -> 统一 .png
#   [bug] S3反复delete/reload使选择失效 -> 独立对象 hide/show
#   [bug] print python2语法 -> print()
#   [增强] 统一相机视角(get_view/set_view) 保证9张图视角一致
#   [增强] 氢键/盐桥/界面残基明细导出 CSV
#   [增强] BSA埋藏面积、核心残基(pLDDT>70)统计
#   [增强] 导出 .pse 会话，便于后续手动微调
#=============================================================

#==================== 配置区（只改这里） ====================
struct_path  = "input/fold_fdgogat_glb1_2025_12_21_16_28 (1)/fold_fdgogat_glb1_2025_12_21_16_28_model_0.cif"
out_dir      = "output"

view_y       = -48      # 全局视角：绕y轴旋转
view_x       = 18       # 全局视角：绕x轴旋转
zoom_buffer  = 1.2      # 全局视图 zoom 余量
close_buffer = 4.0      # 特写视图 orient 余量

dist_cut     = 4.0      # 界面判定: 链间重原子距离(Å)
plddt_filter = 50       # pLDDT低于此值视为无序/不参与界面
core_plddt   = 70       # 核心高可信界面残基阈值
hbond_dist   = 3.2      # 氢键/极性接触距离(Å)
salt_dist    = 4.0      # 盐桥距离(Å)

remove_ligand = True    # True=去掉配体/小分子(原脚本行为)；False=保留
COLOR_A      = "0x0066bb"   # 链A 蓝
COLOR_B      = "0xee6600"   # 链B 橙
IMG_W, IMG_H = 2400, 2000
#=============================================================

import os, csv
from pymol import cmd, stored

main_dir = os.path.join(out_dir, "main_figure")
supp_dir = os.path.join(out_dir, "supp_figure")
data_dir = os.path.join(out_dir, "data")
for d in (main_dir, supp_dir, data_dir):
    os.makedirs(d, exist_ok=True)

#---------------- 载入与预处理 ----------------
cmd.reinitialize()
cmd.load(struct_path, "complex")
cmd.remove("solvent")
cmd.remove("inorganic")
if remove_ligand:
    cmd.remove("hetatm")

chains = cmd.get_chains("complex")
if len(chains) < 2:
    raise RuntimeError("结构中少于2条链，无法进行互作分析。检测到的链: %s" % chains)
chA_id, chB_id = chains[0], chains[1]
print("检测到链: %s | 分析链对: %s vs %s" % (",".join(chains), chA_id, chB_id))

# 每条链独立对象（拆链，后续全部 hide/show，不再 reload）
for ch in chains:
    cmd.create("ch_%s" % ch, "complex and chain %s" % ch)
cmd.disable("complex")
chA, chB = "ch_%s" % chA_id, "ch_%s" % chB_id

cmd.hide("everything")
cmd.set("cartoon_fancy_helices", 1)
cmd.set("ray_shadows", 0)
cmd.bg_color("white")

#---------------- 选择集定义 ----------------
cmd.select("disorder",  "(%s or %s) and b < %f" % (chA, chB, plddt_filter))
cmd.select("raw_if",    "(%s within %f of %s) or (%s within %f of %s)"
                        % (chA, dist_cut, chB, chB, dist_cut, chA))
cmd.select("final_if",  "raw_if and b > %f" % plddt_filter)
cmd.select("core_site", "final_if and b > %f" % core_plddt)
cmd.select("ifA", "final_if and %s" % chA)
cmd.select("ifB", "final_if and %s" % chB)

#---------------- 数据计算 ----------------
all_res     = cmd.count_atoms("(%s or %s) and name CA" % (chA, chB))
dis_num     = cmd.count_atoms("disorder and name CA")
raw_if_num  = cmd.count_atoms("raw_if and name CA")
real_if_num = cmd.count_atoms("final_if and name CA")
core_num    = cmd.count_atoms("core_site and name CA")

# 每条链 pLDDT 统计
chain_stats = []
for ch in chains:
    obj = "ch_%s" % ch
    stored.b = []
    cmd.iterate("%s and name CA" % obj, "stored.b.append(b)")
    n = len(stored.b)
    chain_stats.append([ch, n,
                        round(sum(stored.b)/n, 1) if n else "NA",
                        "%.1f%%" % (100.0*sum(1 for x in stored.b if x >= 70)/n) if n else "NA"])

# 氢键/极性接触（mode=2 带几何角度筛选）
cmd.distance("hb_final", chA, chB, hbond_dist, 2)
try:
    hb_num = len(cmd.get_raw_distance("hb_final") or [])
except Exception:
    hb_num = -1   # 无 get_raw_distance 的旧版 PyMOL
cmd.hide("labels", "hb_final")

# 氢键明细（find_pairs 导出原子对，供 CSV）
hb_pairs = cmd.find_pairs("%s and (donor or acceptor)" % chA,
                          "%s and (donor or acceptor)" % chB,
                          cutoff=hbond_dist)
def pairs_to_rows(pairs):
    """find_pairs 返回 [( (model1,index1),(model2,index2) ), ...]，反查原子信息"""
    def atom_info(t):
        stored.a = []
        cmd.iterate("model %s and index %d" % (t[0], t[1]),
                    "stored.a.append((chain,resn,resi,name))")
        return stored.a[0] if stored.a else ("?", "?", "?", "?")
    rows = []
    for a1, a2 in pairs:
        c1, n1, i1, nm1 = atom_info(a1)
        c2, n2, i2, nm2 = atom_info(a2)
        d = cmd.get_distance("model %s and index %d" % (a1[0], a1[1]),
                             "model %s and index %d" % (a2[0], a2[1]))
        rows.append([c1, n1, i1, nm1, c2, n2, i2, nm2, round(d, 2)])
    return rows
hb_rows = pairs_to_rows(hb_pairs)

# 盐桥（正电 N -- 负电 O，双向）
pos_atoms = "(resn LYS and name NZ) or (resn ARG and name NH1+NH2+NE) or (resn HIS and name ND1+NE2)"
neg_atoms = "(resn ASP and name OD1+OD2) or (resn GLU and name OE1+OE2)"
sb_pairs = (cmd.find_pairs("%s and (%s)" % (chA, pos_atoms),
                           "%s and (%s)" % (chB, neg_atoms), cutoff=salt_dist)
          + cmd.find_pairs("%s and (%s)" % (chB, pos_atoms),
                           "%s and (%s)" % (chA, neg_atoms), cutoff=salt_dist))
sb_rows = pairs_to_rows(sb_pairs)
sb_num = len(sb_rows)
# 可视化用 distance 对象
cmd.distance("sb_final",
             "(%s and (%s)) or (%s and (%s))" % (chA, pos_atoms, chA, neg_atoms),
             "(%s and (%s)) or (%s and (%s))" % (chB, pos_atoms, chB, neg_atoms),
             salt_dist, 0)
cmd.hide("labels", "sb_final")
cmd.select("salt_res", "byres ((%s or %s) within %f of ((%s and (%s)) or (%s and (%s))))"
           % (chA, chB, salt_dist, chA, pos_atoms, chB, pos_atoms))

# 埋藏面积 BSA 估算（get_area 要求单对象，先合并两条链为 pairAB）
cmd.create("pairAB", "%s or %s" % (chA, chB))
cmd.hide("everything", "pairAB")
cmd.disable("pairAB")
area_ab = cmd.get_area("pairAB")
bsa = (cmd.get_area(chA) + cmd.get_area(chB) - area_ab) / 2.0

# 界面残基明细
stored.res = set()
cmd.iterate("final_if and name CA", "stored.res.add((chain,resn,resi))")
if_rows = sorted([list(x) for x in stored.res])

#---------------- 数据导出 ----------------
with open(os.path.join(data_dir, "hbonds.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["chain1","resn1","resi1","atom1","chain2","resn2","resi2","atom2","dist_A"])
    w.writerows(hb_rows)
with open(os.path.join(data_dir, "salt_bridges.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["chain1","resn1","resi1","atom1","chain2","resn2","resi2","atom2","dist_A"])
    w.writerows(sb_rows)
with open(os.path.join(data_dir, "interface_residues.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["chain","resn","resi"])
    w.writerows(if_rows)

verdict = "高可信度互作" if (real_if_num >= 12 and hb_num >= 2) else "互作证据不足"
with open(os.path.join(out_dir, "report.txt"), "w") as f:
    f.write("=== AF3-PyMOL 互作分析报告 ===\n")
    f.write("结构文件: %s\n链对: %s vs %s\n\n" % (struct_path, chA_id, chB_id))
    f.write("[置信度]\n")
    for ch, n, mp, fh in chain_stats:
        f.write("  链%s: %d 残基, 平均pLDDT=%s, pLDDT>=70占比=%s\n" % (ch, n, mp, fh))
    f.write("总氨基酸数: %d\n无序残基(pLDDT<%d): %d (%.2f%%)\n\n"
            % (all_res, plddt_filter, dis_num, 100.0*dis_num/all_res if all_res else 0))
    f.write("[界面与互作]\n")
    f.write("原始界面残基(<%gA): %d\n" % (dist_cut, raw_if_num))
    f.write("过滤后有效界面残基: %d\n" % real_if_num)
    f.write("核心高可信界面残基(pLDDT>%d): %d\n" % (core_plddt, core_num))
    f.write("氢键/极性接触数: %d\n" % hb_num)
    f.write("盐桥数: %d\n" % sb_num)
    f.write("埋藏面积BSA(估算): %.0f A^2\n\n" % bsa)
    f.write("[判定] 有效界面>=12 且 氢键>=2 -> %s\n" % verdict)
    f.write("明细见 data/ 目录下 CSV。\n")

#---------------- 相机视角（9张图保持一致） ----------------
def build_global_view():
    cmd.orient("complex")
    cmd.turn("y", view_y)
    cmd.turn("x", view_x)
    cmd.zoom("complex", zoom_buffer)
    return cmd.get_view()

def render_save(path, close=False, focus="final_if"):
    if close:
        cmd.orient(focus, close_buffer)
    else:
        cmd.set_view(GLOBAL_VIEW)
    cmd.png(path, IMG_W, IMG_H, dpi=300, ray=1)
    print("已导出: %s" % path)

def show_pair():
    cmd.hide("everything")
    cmd.show("cartoon", "%s or %s" % (chA, chB))
    cmd.color(COLOR_A, chA)
    cmd.color(COLOR_B, chB)

cmd.hide("everything")
cmd.show("cartoon", "complex")
GLOBAL_VIEW = build_global_view()

#==================== 补充质控图 S1~S5 ====================
# S1 pLDDT 全局着色
show_pair()
cmd.spectrum("b", "blue_white_red", "complex", minimum=0, maximum=100)
render_save(os.path.join(supp_dir, "S1_plddt_map.png"))

# S2 未过滤原始界面
show_pair()
cmd.show("sticks", "raw_if")
cmd.color("red", "raw_if")
render_save(os.path.join(supp_dir, "S2_raw_interface.png"))

# S3 单体展示（独立对象 hide/show，无需 reload）
cmd.hide("everything")
cmd.show("cartoon", chA)
cmd.color(COLOR_A, chA)
cmd.orient(chA)
cmd.png(os.path.join(supp_dir, "S3_chainA_only.png"), IMG_W, IMG_H, dpi=300, ray=1)
cmd.hide("everything")
cmd.show("cartoon", chB)
cmd.color(COLOR_B, chB)
cmd.orient(chB)
cmd.png(os.path.join(supp_dir, "S3_chainB_only.png"), IMG_W, IMG_H, dpi=300, ray=1)

# S4 整体半透明表面
show_pair()
cmd.show("surface", "%s or %s" % (chA, chB))
cmd.set("transparency", 0.3, chA)
cmd.set("transparency", 0.3, chB)
render_save(os.path.join(supp_dir, "S4_surface_overview.png"))

# S5 界面口袋裁剪表面（显示界面附近的表面区域）
cmd.hide("everything")
cmd.show("surface", "(%s or %s) within 6 of final_if" % (chA, chB))
cmd.set("transparency", 0.3, chA)
cmd.set("transparency", 0.3, chB)
cmd.color(COLOR_A, chA); cmd.color(COLOR_B, chB)
cmd.color("red", "final_if")
render_save(os.path.join(supp_dir, "S5_binding_pocket.png"), close=True)

#==================== 正文主图 A/B/C/D ====================
# FigA 复合物整体视图
show_pair()
cmd.show("sticks", "final_if")
cmd.color("red", "final_if")
render_save(os.path.join(main_dir, "FigA_complex_overview.png"))

# FigB 作用力总图（最核心证据）
show_pair()
cmd.show("sticks", "final_if")
cmd.color("red", "final_if")
cmd.show("sticks", "salt_res")
cmd.color("magenta", "salt_res")
cmd.set("dash_color", "yellow", "hb_final")
cmd.set("dash_color", "magenta", "sb_final")
cmd.set("dash_width", 3)
cmd.enable("hb_final"); cmd.enable("sb_final")
render_save(os.path.join(main_dir, "FigB_interaction_detail.png"))
cmd.disable("hb_final"); cmd.disable("sb_final")

# FigC 核心高可信残基标注
show_pair()
cmd.show("sticks", "core_site")
cmd.color("yellow", "core_site")
cmd.label("core_site and name CA", '"%s%s" % (resn, resi)')
cmd.set("label_size", 16)
cmd.set("label_color", "black")
render_save(os.path.join(main_dir, "FigC_key_residues.png"), close=True, focus="core_site")
cmd.label("core_site", "")

# FigD 口袋放大特写（表面+cartoon）
show_pair()
cmd.show("surface", "(%s or %s) within 6 of final_if" % (chA, chB))
cmd.set("transparency", 0.4, chA)
cmd.set("transparency", 0.4, chB)
cmd.color("red", "final_if")
render_save(os.path.join(main_dir, "FigD_pocket_closeup.png"), close=True)

# 保存会话，便于 GUI 中打开微调
cmd.save(os.path.join(out_dir, "af3_analysis.pse"))

print("=" * 46)
print("全部 9 张图片导出完成！正文4张 | 补充5张")
print("量化报告: %s" % os.path.join(out_dir, "report.txt"))
print("明细数据: %s (CSV x3)" % data_dir)
print("会话文件: %s" % os.path.join(out_dir, "af3_analysis.pse"))
print("判定结果: %s" % verdict)
print("=" * 46)
