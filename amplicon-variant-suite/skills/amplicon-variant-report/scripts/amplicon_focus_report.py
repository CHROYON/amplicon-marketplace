#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""amplicon_focus_report.py — 聚焦区间的碱基比例热图 / indel 折线图 / 指定位点跨样本非参考碱基频率放大图。

在 PyCharm 里直接 Run（无参数）用顶部 CONFIG 默认值；
命令行或 skill 调用时用 --result --ref --start --end --pos --outdir 覆盖，即可复用到其它数据。

数据流：result/<sample>/<sample>.coverage.tsv（amplicon_longread.py 的产物）+ 参考 FASTA
       -> result/focus/
            index.html               关注位点非参考碱基频率放大图 + 整体构成条 + 数值明细表 + 各样本聚焦报告导航
            <sample>.focus.html      每样本：合并式热图（顶部 reference 标注行 + 碱基色阶）+
                                       indel 折线图 + 逐位点明细表
            <sample>.focus.tsv       每样本区间内逐位点比例表（4 位小数）

口径与 base_proportion.py 完全一致：
  pct_X = X / depth * 100（X ∈ A,C,G,T,N，合计 100%）；pct_del / pct_ins 单独计算，不参与合计。
热图格内不标数字（保持图面干净），精确值见悬停 tooltip 与下方明细表 / TSV（4 位小数）。
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
from html import escape as _esc

# ---- 顶部默认配置：PyCharm 无参数运行时生效，可用命令行覆盖 -----------------
CONFIG_RESULT = r"E:\data\result"  # 仅 PyCharm 无参运行时的默认值，请用命令行 --result 覆盖
CONFIG_REF = r"E:\data\amplicons.fa"  # 仅 PyCharm 无参运行时的默认值，请用命令行 --ref 覆盖
CONFIG_START = 769
CONFIG_END = 829
CONFIG_POS = 799
CONFIG_PAD = 21          # 以重点编辑位置为中心的窗口半径（bp），前后各 CONFIG_PAD
CONFIG_CLUSTER_GAP = 42  # 相邻编辑位点间距 ≤ 此值归为「同一段连续编辑」，默认 2×pad
# ---------------------------------------------------------------------------

BASES = ("A", "C", "G", "T", "N")
# 碱基身份色（用于 reference 标注行字母、左侧行标签、indel/放大图区分）
COLORS = {"A": "#6baed6", "C": "#74c69d", "G": "#f4a259",
          "T": "#e76f51", "N": "#b0b7bd"}
# 热图统一连续色阶（ColorBrewer Blues 两端）：白 -> 深蓝
CMAP_LO = (33, 102, 172)    # 低占比 -> 深蓝
CMAP_HI = (178, 24, 43)     # 高占比 -> 深红；中点 50% 为白（仿参考模板的 RdBu 发散色）


def natural(s: str):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


def read_stats_kv(result_dir, sample):
    """读 <sample>.stats.txt 全量「key\\tvalue」为 dict（含运行参数段），找不到返回 None。

    兼容两种输出位置：<result>/<sample>/<sample>.stats.txt（批量模式）与
    <result>/<sample>.stats.txt（单样本模式，如 UN）。供计数统计与 QC 参数共用。
    """
    for cand in (os.path.join(result_dir, sample, sample + ".stats.txt"),
                 os.path.join(result_dir, sample + ".stats.txt")):
        if not os.path.isfile(cand):
            continue
        kv = {}
        with open(cand, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if "\t" not in line:
                    continue
                k, v = line.split("\t", 1)
                kv[k.strip()] = v.strip()
        if kv:
            return kv
    return None


def load_mapping_stats(result_dir, sample):
    """读该样本的 mapping/质控统计：优先 summary.tsv，缺失回退到 stats.txt。

    返回 dict（total_reads / mapped / valid / valid_pct / mean_depth / snv / ins / del）；
    两处都没有则返回 None。valid_pct 口径统一为「有效 reads / 总 reads」。
    """
    summary = os.path.join(result_dir, "summary.tsv")
    if os.path.isfile(summary):
        with open(summary, "r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("sample") == sample:
                    return {k: row.get(k, "") for k in
                            ("total_reads", "mapped", "valid", "valid_pct",
                             "mean_depth", "snv", "ins", "del")}
    kv = read_stats_kv(result_dir, sample)
    if not kv:
        return None
    vp = ""
    for line_k, line_v in kv.items():
        if line_k == "有效 reads":        # 质控漏斗最后一行的 pct_of_total
            parts = [p.strip() for p in line_v.split("\t")]
            if parts:
                vp = parts[-1].replace("%", "")
    return {"total_reads": kv.get("total_reads", ""),
            "mapped": kv.get("mapped_reads", ""),
            "valid": kv.get("valid_reads", ""),
            "valid_pct": vp,
            "mean_depth": kv.get("coverage_mean", ""),
            "snv": kv.get("snv", ""),
            "ins": kv.get("insertions", ""),
            "del": kv.get("deletions", "")}


# QC 展示字段（配置驱动）：分组 -> [(显示名, 键, 单位)]。
# 键来自 stats.txt「运行参数（便于复现）」段与 qc_config 拆分出的项；
# 缺失一律渲染 —，因此换平台/换样本/字段增删都不会报错。
QC_FIELDS = [
    ("平台 / 模式", [("模式", "mode", ""), ("重叠区去重", "overlap_removal", "")]),
    ("比对质控", [("最短读长 min_len", "min_len", ""),
                ("比对质量 mapq ≥", "mapq", ""),
                ("碱基质量 bq ≥", "bq", ""),
                ("比对占比 aln_frac ≥", "aln_frac", ""),
                ("软裁剪 softclip ≤", "softclip", ""),
                ("最低 BQ", "min_base_quality", ""),
                ("最低 MAPQ", "min_mapping_quality", ""),
                ("平均质量 min_meanq ≥", "min_meanq", ""),
                ("扩增子覆盖 ≥", "min_amplicon_cov", "")]),
    ("变异检出阈值", [("最低深度 min_depth", "min_depth", ""),
                 ("最低支持 reads", "min_alt_reads", ""),
                 ("最低 VAF", "min_vaf", ""),
                 ("最大 indel 长度", "max_indel_len", ""),
                 ("indel 邻接屏蔽", "mask_near_indel", ""),
                 ("drop_flag", "drop_flag", "")]),
]


def load_qc_params(result_dir, sample):
    """读该样本实际生效的 QC 参数：stats.txt 运行参数段 + 拆开的 qc_config；无则 None。"""
    kv = read_stats_kv(result_dir, sample)
    if not kv:
        return None
    qc = dict(kv)
    raw = kv.get("qc_config", "")
    for part in raw.split(","):
        if "=" in part:
            k, v = part.split("=", 1)
            qc[k.strip()] = v.strip()
    qc["qc_config"] = raw
    return qc


def render_qcbar(qc):
    """把 QC 参数渲染成分组条；字段缺失显示 —；附原始 qc_config 便于核对。"""
    if not qc:
        return '<span class="k">未找到该样本的 QC 参数（stats.txt）</span>'
    rows = []
    for title, fields in QC_FIELDS:
        cells = []
        for label, key, unit in fields:
            val = qc.get(key, "")
            shown = (_esc(str(val)) + _esc(unit)) if val not in ("", None) else "—"
            cells.append('<span class="item"><span class="k">%s</span> <b>%s</b></span>'
                         % (_esc(label), shown))
        rows.append('<div class="qcrow"><span class="qct">%s</span>%s</div>'
                    % (_esc(title), "".join(cells)))
    if qc.get("qc_config"):
        rows.append('<div class="qcrow"><span class="qct">qc_config（原始）</span>'
                    '<code>%s</code></div>' % _esc(qc["qc_config"]))
    return "".join(rows)


def find_samples(result_dir):
    out = []
    for d in os.listdir(result_dir):
        p = os.path.join(result_dir, d)
        if os.path.isdir(p) and os.path.isfile(os.path.join(p, d + ".coverage.tsv")):
            out.append(d)
    return sorted(out, key=natural)


def load_reference(path):
    name, parts = None, []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is None:
                    name = line[1:].split()[0]
            elif line:
                parts.append(line)
    return name, "".join(parts).upper()


def read_region(cov_path, start, end):
    """读 coverage.tsv，返回 [start,end] 内逐位点 dict（含比例）。"""
    rows = {}
    with open(cov_path, "r", encoding="utf-8-sig", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            pos = int(r["pos"])
            if pos < start or pos > end:
                continue
            depth = int(r["depth"])
            rec = {"pos": pos, "ref": r["ref"].upper(), "depth": depth,
                   "del": int(r["del"]), "ins": int(r["ins"])}
            for b in BASES:
                rec[b] = int(r[b])
            if depth > 0:
                for b in BASES:
                    rec["pct_" + b] = rec[b] / depth * 100.0
                rec["pct_del"] = rec["del"] / depth * 100.0
                rec["pct_ins"] = rec["ins"] / depth * 100.0
            else:
                for b in BASES:
                    rec["pct_" + b] = 0.0
                rec["pct_del"] = rec["pct_ins"] = 0.0
            rows[pos] = rec
    return rows


def region_records(rows, ref_seq, start, end):
    """按 [start,end] 连续补全位点（无覆盖处 depth=0），并挂参考碱基。"""
    out = []
    for pos in range(start, end + 1):
        refb = ref_seq[pos - 1] if 0 < pos <= len(ref_seq) else "N"
        rec = rows.get(pos)
        if rec is None:
            rec = {"pos": pos, "ref": refb, "depth": 0, "del": 0, "ins": 0}
            for b in BASES:
                rec[b] = 0
                rec["pct_" + b] = 0.0
            rec["pct_del"] = rec["pct_ins"] = 0.0
        rec["ref"] = refb  # 以参考 FASTA 为准
        out.append(rec)
    return out


# ---------------------------------------------------------------------------
# 每样本聚焦 HTML（合并式学术热图）
# ---------------------------------------------------------------------------
SAMPLE_HTML = """<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__SAMPLE__ · 聚焦 __START__-__END__</title>
<style>
  :root { --border:#d7dee3; --ink:#1f2d3d; --muted:#6b7a88; --pos:#b8860b; }
  * { box-sizing:border-box; }
  body { margin:0; padding:22px 26px; font-family:"Helvetica Neue","Segoe UI",
         "Microsoft YaHei",Arial,sans-serif; color:var(--ink); background:#fff;
         font-size:13px; line-height:1.5; }
  h1 { font-size:17px; margin:0 0 2px; font-weight:600; letter-spacing:.2px; }
  h2 { font-size:13px; margin:30px 0 10px; font-weight:600; color:#33414e;
       letter-spacing:.2px; }
  h2 .no { color:#1565c0; margin-right:6px; }
  .sub { color:var(--muted); margin-bottom:4px; font-size:12px; }
  .tag { display:inline-block; background:#fbf3d5; border:1px solid #e6c96a;
         color:#8d6e00; border-radius:4px; padding:0 8px; margin-left:8px; font-size:12px; }
  .mapbar { display:flex; flex-wrap:wrap; gap:14px; margin:10px 0 2px; padding:8px 12px;
            background:#f4f8fb; border:1px solid #dbe6ee; border-radius:5px; font-size:12px; }
  .mapbar .k, .qcbar .k { color:#6b7a88; }  .mapbar b, .qcbar b { color:#1565c0; font-weight:600; }
  .qcbox { margin:8px 0 6px; }
  .qcbox > summary { cursor:pointer; font-size:12px; font-weight:600; color:#33414e;
                     padding:5px 10px; background:#f4f8fb; border:1px solid #dbe6ee;
                     border-radius:5px; width:fit-content; }
  .qcbar { margin-top:6px; padding:8px 12px; background:#fbfcfd;
           border:1px solid #e3e9ee; border-radius:5px; font-size:12px; }
  .qcrow { display:flex; flex-wrap:wrap; align-items:baseline; gap:12px;
           padding:4px 0; border-bottom:1px dashed #e8edf1; }
  .qcrow:last-child { border-bottom:none; }
  .qct { min-width:96px; font-weight:600; color:#33414e; }
  .qcbar code { font-size:11.5px; color:#1565c0; word-break:break-all; }
  .panel { overflow-x:auto; padding:6px 2px; }
  svg { display:block; }
  .note { color:var(--muted); font-size:11.5px; margin-top:4px; }
  table { border-collapse:collapse; font-size:11.5px; margin-top:6px; }
  th, td { border:1px solid var(--border); padding:3px 6px; text-align:right; }
  th { background:#f4f6f8; font-weight:600; }
  td.l, th.l { text-align:left; }
  tr.star td { background:#fbf3d5; font-weight:600; }
  a { color:#1565c0; text-decoration:none; }
</style>
</head>
<body>
<h1>__SAMPLE__<span class="tag">关注位点 __POS__（参考 __POSREF__）</span></h1>
<div class="sub">聚焦区间 __CHROM__:__START__-__END__ · 参考 <b>__CHROM__</b> ·
  数据 <code>__SAMPLE__.coverage.tsv</code> · <a href="index.html">返回汇总</a></div>
<div class="mapbar">__MAPBAR__</div>
<details class="qcbox">
  <summary>QC / 运行参数（本次实际生效，来自 stats.txt）</summary>
  <div class="qcbar">__QCBAR__</div>
</details>

<h2><span class="no">1</span>碱基比例热图（顶部为 reference 标注行）</h2>
<div class="panel" id="heatBox"></div>
<div class="note">红蓝色阶表示各碱基占比（0% 蓝 → 50% 白 → 100% 红，线性发散，同参考模板）；参考碱基所在格加框、__POS__ 整列金色外框。格内默认显示占比数值（1 位小数）；悬停看完整 4 位精度，下方明细表同值。</div>

<h2><span class="no">2</span>Indel 折线图（缺失 del% / 插入 ins%，相对深度）</h2>
<div class="panel" id="indelBox"></div>
<div class="note">圆点为该位点 del% / ins%（非 0 标注数值，1 位小数），悬停看完整精度；不参与碱基占比合计。</div>

<h2><span class="no">3</span>逐位点明细（__START__-__END__）</h2>
<div class="panel"><table id="tbl"></table></div>

<script>
const SAMPLE=__J_SAMPLE__, CHROM=__J_CHROM__, START=__J_START__, END=__J_END__, POS=__J_POS__;
const ROWS=__J_ROWS__;           // [{pos,ref,depth,A..N,del,ins,pct_A..pct_N,pct_del,pct_ins}]
const COLORS=__J_COLORS__;
const C0=__J_C0__, C1=__J_C1__;
const BASES=["A","C","G","T","N"];

/* 布局常量 */
const CW=26, LAB=82, RH=34, RTOP=34, AXH=30, CBH=48, GX=1;
function X(i){ return LAB + i*CW; }
function cmap(t){                       // 蓝(0)->白(50)->红(100)，线性发散，仿参考模板
  t=Math.max(0,Math.min(1,t));
  const M=[247,247,247];               // 中点白
  let r,g,b;
  if(t<0.5){ const s=t/0.5;
    r=Math.round(C0[0]+(M[0]-C0[0])*s);
    g=Math.round(C0[1]+(M[1]-C0[1])*s);
    b=Math.round(C0[2]+(M[2]-C0[2])*s);
  } else { const s=(t-0.5)/0.5;
    r=Math.round(M[0]+(C1[0]-M[0])*s);
    g=Math.round(M[1]+(C1[1]-M[1])*s);
    b=Math.round(M[2]+(C1[2]-M[2])*s);
  }
  return "rgb("+r+","+g+","+b+")";
}
function cellText(t){ return Math.abs(t-0.5)>0.3 ? "#fff" : "#1f2d3d"; }
function f1(v){ return v.toFixed(1); } function f4(v){ return v.toFixed(4); }

/* ---------- 1. 合并式热图：顶部 reference 标注行 + 5 行碱基色阶 ---------- */
function renderHeat(){
  const n=ROWS.length, W=LAB+n*CW+10;
  const topY=10, refH=RTOP, heatY=topY+refH+6, heatH=BASES.length*RH;
  const axY=heatY+heatH, H=axY+AXH+CBH+6;
  let s="<svg width='"+W+"' height='"+H+"' xmlns='http://www.w3.org/2000/svg'>";
  /* 纵向轴标题 */
  s+="<text x='16' y='"+(heatY+heatH/2)+"' font-size='11' fill='#33414e' text-anchor='middle' "+
     "transform='rotate(-90 16 "+(heatY+heatH/2)+")'>碱基</text>";
  /* --- reference 标注行 --- */
  s+="<text x='"+(LAB-10)+"' y='"+(topY+refH/2+4)+"' font-size='11' text-anchor='end' "+
     "fill='#33414e' font-weight='600'>Ref</text>";
  ROWS.forEach((r,i)=>{
    const x=X(i), star=(r.pos===POS);
    s+="<rect x='"+(x+GX/2)+"' y='"+(topY+GX/2)+"' width='"+(CW-GX)+"' height='"+(refH-GX)+"' "+
       "fill='"+(star?"#fbf3d5":"#f1f4f6")+"'/>";
    s+="<text x='"+(x+CW/2)+"' y='"+(topY+refH/2+4)+"' font-size='10' text-anchor='middle' "+
       "fill='"+(COLORS[r.ref]||"#333")+"' font-weight='700'>"+r.ref+(star?"★":"")+"</text>";
  });
  /* --- 5 行热图 --- */
  BASES.forEach((b,bi)=>{
    const y=heatY+bi*RH;
    s+="<text x='"+(LAB-10)+"' y='"+(y+RH/2+4)+"' font-size='12' text-anchor='end' "+
       "fill='"+COLORS[b]+"' font-weight='600'>"+b+"</text>";
    ROWS.forEach((r,i)=>{
      const x=X(i), v=r["pct_"+b], isRef=(r.ref===b);
      s+="<rect x='"+(x+GX/2)+"' y='"+(y+GX/2)+"' width='"+(CW-GX)+"' height='"+(RH-GX)+"' "+
         "fill='"+cmap(v/100)+"'"+
         (isRef?" stroke='#33414e' stroke-width='1'":"")+">"+
         "<title>"+SAMPLE+"  "+r.pos+"  ref "+r.ref+"  ·  "+b+"  "+f4(v)+"%  ("+r[b]+"/"+r.depth+")</title></rect>";
      /* 格内默认显示占比数值（1 位小数） */
      s+="<text x='"+(x+CW/2)+"' y='"+(y+RH/2+3)+"' font-size='8.5' text-anchor='middle' "+
         "fill='"+cellText(v/100)+"'>"+f1(v)+"</text>";
    });
  });
  /* --- 799 整列金色外框 --- */
  ROWS.forEach((r,i)=>{
    if(r.pos!==POS) return; const x=X(i);
    s+="<rect x='"+(x+GX/2)+"' y='"+(topY+GX/2)+"' width='"+(CW-GX)+"' height='"+(refH+6+heatH-GX)+"' "+
       "fill='none' stroke='#c9a227' stroke-width='1.6'/>";
  });
  /* --- 底部坐标（竖排） --- */
  ROWS.forEach((r,i)=>{
    const cx=X(i)+CW/2, star=(r.pos===POS);
    s+="<text x='"+cx+"' y='"+(axY+8)+"' font-size='8.5' text-anchor='end' "+
       "transform='rotate(-60 "+cx+" "+(axY+8)+")' "+
       "fill='"+(star?"#b8860b":"#8a97a3")+"' font-weight='"+(star?700:400)+"'>"+r.pos+(star?"★":"")+"</text>";
  });
  /* --- 色标条 --- */
  const cbX=LAB, cbW=n*CW, cbY=axY+AXH, cbH=12, seg=60;
  for(let k=0;k<seg;k++){
    s+="<rect x='"+(cbX+cbW*k/seg)+"' y='"+cbY+"' width='"+(cbW/seg+0.5)+"' height='"+cbH+"' fill='"+cmap(k/(seg-1))+"'/>";
  }
  s+="<rect x='"+cbX+"' y='"+cbY+"' width='"+cbW+"' height='"+cbH+"' fill='none' stroke='#cfd8dc'/>";
  for(let g=0; g<=4; g++){ const v=100*g/4, x=cbX+cbW*g/4;
    s+="<text x='"+x+"' y='"+(cbY+cbH+12)+"' font-size='8.5' text-anchor='middle' fill='#8a97a3'>"+v+"</text>"; }
  s+="<text x='"+(cbX+cbW/2)+"' y='"+(cbY+cbH+26)+"' font-size='10' text-anchor='middle' fill='#6b7a88'>碱基占比 %（0 蓝 · 50 白 · 100 红）</text>";
  document.getElementById("heatBox").innerHTML=s+"</svg>";
}

/* ---------- 2. indel 折线（与热图同宽对齐，x 轴挂 reference 碱基） ---------- */
function renderIndel(){
  const n=ROWS.length, W=LAB+n*CW+10;
  const PT=30, PB=54, H=230, ph=H-PB-PT;
  let mx=0.5; ROWS.forEach(r=>{ mx=Math.max(mx,r.pct_del,r.pct_ins); });
  const nice=Math.ceil(mx*1.15*10)/10;
  const Y=v=>PT+ph*(1-v/nice);
  let s="<svg width='"+W+"' height='"+H+"' xmlns='http://www.w3.org/2000/svg'>";
  /* 图例 */
  s+="<line x1='"+LAB+"' y1='14' x2='"+(LAB+22)+"' y2='14' stroke='#c62828' stroke-width='1.6'/>";
  s+="<text x='"+(LAB+28)+"' y='18' font-size='10' fill='#33414e'>del%</text>";
  s+="<line x1='"+(LAB+72)+"' y1='14' x2='"+(LAB+94)+"' y2='14' stroke='#1565c0' stroke-width='1.6'/>";
  s+="<text x='"+(LAB+100)+"' y='18' font-size='10' fill='#33414e'>ins%</text>";
  /* 网格 + y 轴 */
  for(let g=0; g<=4; g++){ const v=nice*g/4, y=Y(v);
    s+="<line x1='"+LAB+"' y1='"+y+"' x2='"+(W-8)+"' y2='"+y+"' stroke='#eef2f4'/>";
    s+="<text x='"+(LAB-8)+"' y='"+(y+3)+"' font-size='9' text-anchor='end' fill='#8a97a3'>"+v.toFixed(1)+"</text>"; }
  s+="<text x='16' y='"+(PT+ph/2)+"' font-size='11' fill='#33414e' text-anchor='middle' "+
     "transform='rotate(-90 16 "+(PT+ph/2)+")'>占深度 %</text>";
  /* 两条折线 */
  [["pct_del","#c62828",-9,"del"],["pct_ins","#1565c0",13,"ins"]].forEach(([key,col,dy,nm])=>{
    let pts=""; ROWS.forEach((r,i)=>{ pts+=(pts?" ":"")+(X(i)+CW/2)+","+Y(r[key]); });
    s+="<polyline points='"+pts+"' fill='none' stroke='"+col+"' stroke-width='1.4'/>";
    ROWS.forEach((r,i)=>{ const cx=X(i)+CW/2, cy=Y(r[key]);
      s+="<circle cx='"+cx+"' cy='"+cy+"' r='2.1' fill='"+col+"'>"+
         "<title>"+SAMPLE+"  "+r.pos+"  "+nm+"  "+f4(r[key])+"%  ("+(key==='pct_del'?r.del:r.ins)+"/"+r.depth+")</title></circle>";
      if(r[key]>0 || r.pos===POS)
        s+="<text x='"+cx+"' y='"+(cy+dy)+"' font-size='8' text-anchor='middle' fill='"+col+"'>"+f1(r[key])+"</text>";
    });
  });
  /* 799 竖直参考线 */
  ROWS.forEach((r,i)=>{ if(r.pos!==POS) return; const cx=X(i)+CW/2;
    s+="<line x1='"+cx+"' y1='"+PT+"' x2='"+cx+"' y2='"+(PT+ph)+"' stroke='#c9a227' stroke-width='1' stroke-dasharray='3,3'/>";
  });
  /* x 轴：坐标（每5个+799） + reference 碱基 */
  ROWS.forEach((r,i)=>{ const cx=X(i)+CW/2, star=(r.pos===POS);
    if(i%5===0 || star)
      s+="<text x='"+cx+"' y='"+(H-30)+"' font-size='8.5' text-anchor='middle' "+
         "fill='"+(star?"#b8860b":"#8a97a3")+"' font-weight='"+(star?700:400)+"'>"+r.pos+(star?"★":"")+"</text>";
    s+="<text x='"+cx+"' y='"+(H-12)+"' font-size='8' text-anchor='middle' "+
       "fill='"+(COLORS[r.ref]||"#333")+"'>"+r.ref+"</text>";
  });
  document.getElementById("indelBox").innerHTML=s+"</svg>";
}

/* ---------- 3. 明细表 ---------- */
function renderTable(){
  let h="<tr><th class='l'>pos</th><th>ref</th><th>depth</th>"+
        BASES.map(b=>"<th>"+b+"%</th>").join("")+"<th>del%</th><th>ins%</th></tr>";
  ROWS.forEach(r=>{
    h+="<tr"+(r.pos===POS?" class='star'":"")+"><td class='l'>"+r.pos+(r.pos===POS?" ★":"")+"</td>"+
       "<td style='color:"+COLORS[r.ref]+";font-weight:700'>"+r.ref+"</td><td>"+r.depth.toLocaleString()+"</td>"+
       BASES.map(b=>"<td>"+f4(r["pct_"+b])+"</td>").join("")+
       "<td>"+f4(r.pct_del)+"</td><td>"+f4(r.pct_ins)+"</td></tr>";
  });
  document.getElementById("tbl").innerHTML=h;
}

renderHeat(); renderIndel(); renderTable();
</script>
</body>
</html>
"""


# ---------------------------------------------------------------------------
# 跨样本汇总 index.html（关注位点非参考碱基频率放大图 + 导航）
# ---------------------------------------------------------------------------
INDEX_HTML = """<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>聚焦 __START__-__END__ · __POS__ 位点非参考碱基频率</title>
<style>
  body { margin:0; padding:22px 26px; font-family:"Helvetica Neue","Segoe UI",
         "Microsoft YaHei",Arial,sans-serif; color:#1f2d3d; background:#fff; font-size:13px; }
  h1 { font-size:18px; margin:0 0 2px; font-weight:600; font-style:italic; }
  h2 { font-size:13px; margin:26px 0 10px; font-weight:600; color:#33414e; }
  h2 .no { color:#1565c0; margin-right:6px; }
  .sub { color:#6b7a88; font-size:12px; }
  .panel { overflow-x:auto; padding:6px 2px; }
  .note { color:#6b7a88; font-size:11.5px; margin-top:4px; }
  ul { columns:4; list-style:none; padding:0; margin:6px 0; }
  li { margin:4px 0; }
  a { color:#1565c0; text-decoration:none; }
  .legend { display:flex; flex-wrap:wrap; gap:5px 14px; align-items:center; margin:9px 0 3px;
            font-size:11.5px; color:#41505e; }
  .sw { display:inline-block; width:11px; height:11px; border-radius:2px; margin-right:5px; vertical-align:-1px; }
  .legend .z  { display:inline-block; width:9px; height:9px; border-radius:50%; border:1.4px solid #9aa7b0;
                background:#fff; margin-right:5px; vertical-align:-1px; }
  .legend .dash { display:inline-block; width:20px; border-top:2px dashed #d1495b; margin-right:5px; vertical-align:3px; }
  .cap { font-size:12px; font-weight:600; color:#33414e; margin:20px 0 2px; }
  .cap small { font-weight:400; color:#6b7a88; font-size:11.5px; margin-left:8px; }
  .axisnote { color:#6b7a88; font-size:11.5px; margin:2px 0 4px; line-height:1.7; }
  table.dt { border-collapse:collapse; font-size:11.5px; margin:8px 0 4px; }
  table.dt th, table.dt td { border:1px solid #e3e9ee; padding:5px 9px; text-align:right;
                             font-variant-numeric:tabular-nums; white-space:nowrap; }
  table.dt th { background:#f6f9fb; color:#41505e; font-weight:600; }
  table.dt td.s { text-align:left; font-weight:600; }
  table.dt tr:nth-child(even) td { background:#fbfcfd; }
  table.dt td.zero { color:#aab5be; }
  table.dt td.tot { font-weight:600; color:#1565c0; }
</style>
</head>
<body>
<h1>__POS__ 位点非参考碱基频率 · 跨样本放大视图</h1>
<div class="sub">参考 __CHROM__，__POS__ 位点参考碱基 <b>__POSREF__</b> · 聚焦区间 __START__-__END__ ·
  仅此一个位点的跨样本对比，不涉及其它位点的整体合并。</div>
<div class="axisnote" id="axisNote"></div>
__CLUSTER_NOTE__
<div class="legend" id="legend"></div>

<div class="cap">① 整体构成（0–100% 原尺度）<small>矮化构成条，仅作整体印象；参考碱基占 &gt;99%，非参考碱基在此尺度下不足 1px，故不标数值、不作读数依据</small></div>
<div class="panel" id="overviewBox"></div>

<div class="cap">② 非参考碱基频率放大主图<small>y 轴已放大，显示 A / C / T / N 各自的占比 %</small></div>
<div class="panel" id="stackBox"></div>
<div class="axisnote" id="noiseNote"></div>

<div class="cap">③ 逐样本数值明细<small>单位 %，2 位小数；悬停主图元素可见 4 位精度与 read 数</small></div>
<div class="panel" id="tableBox"></div>

<h2><span class="no">·</span>各样本聚焦报告（__START__-__END__ 热图 + indel 折线）</h2>
<ul>__LINKS__</ul>

<script>
const CHROM=__J_CHROM__, POS=__J_POS__, POSREF=__J_POSREF__;
const DATA=__J_STACK__;         // [{sample,label,depth,A..N,pct_A..pct_N}]
const COLORS=__J_COLORS__;
const BASES=["A","C","G","T","N"];
const ALT=BASES.filter(b=>b!==POSREF);   // 非参考碱基（主图只画这些）
const REFCOL="#d9e0e6";                   // 整体构成条里参考碱基的弱化色
const NOISE=0.1;                          // 测序/比对背景线 %：≈1 read @ depth 1000
const f2=v=>v.toFixed(2), f4=v=>v.toFixed(4);
function altOf(d,b){ return d["pct_"+b]; }
function altSum(d){ let t=0; ALT.forEach(b=>t+=altOf(d,b)); return t; }

// 放大轴：按非参考碱基最大值自适应，取「好看」的刻度步长，约 5 格
let MAXV=0; DATA.forEach(d=>ALT.forEach(b=>{ if(altOf(d,b)>MAXV) MAXV=altOf(d,b); }));
const STEPS=[0.02,0.05,0.1,0.2,0.5,1,2,5,10,20,50];
const STEP=STEPS.find(s=>Math.ceil(MAXV*1.15/s)<=5)||50;
const YMAX=Math.max(STEP*2, Math.ceil(MAXV*1.15/STEP)*STEP);
let refMin=100, refMax=0;
DATA.forEach(d=>{ const v=d["pct_"+POSREF]; if(v<refMin)refMin=v; if(v>refMax)refMax=v; });
document.getElementById("axisNote").innerHTML =
  "参考碱基 <b>"+POSREF+"</b> 占 <b>"+f2(refMin)+"–"+f2(refMax)+"%</b>；"+
  "② 主图 y 轴放大至 <b>0–"+f2(YMAX)+"%</b>（相当于原 0–100% 尺度的 "+Math.round(100/YMAX)+" 倍），"+
  "用于辨认 0–"+f2(MAXV)+"% 量级的非参考碱基。① 为原尺度整体印象，两图读数口径不同。";
document.getElementById("noiseNote").innerHTML =
  "红色虚线为<b>测序/比对背景参考线 "+f2(NOISE)+"%</b>（约等于 depth=1000 时 1 条 read 的占比）："+
  "低于或接近该线的信号多为测序误差或比对噪声，不能据此判定编辑事件。"+
  "空心圈 ○ 表示该碱基未检出（0 reads）；柱高为真实占比在放大轴上的映射，未做最小高度放大。";
document.getElementById("legend").innerHTML =
  ALT.map(b=>"<span class='sw' style='background:"+COLORS[b]+"'></span>"+b).join("")+
  "<span class='sw' style='background:"+REFCOL+"'></span>"+POSREF+"（参考，仅①）"+
  "<span class='z'></span>未检出 0"+
  "<span class='dash'></span>背景线 "+f2(NOISE)+"%（≈1 read/1000×）";

/* ① 整体构成条：0–100% 原尺度，矮化，不标数值（仅作整体印象） */
(function overview(){
  const n=DATA.length, LAB=64, SLOT=42, CW=26, H=62, PT=8, BH=20, W=LAB+n*SLOT+20;
  let s="<svg width='"+W+"' height='"+H+"' xmlns='http://www.w3.org/2000/svg'>";
  const order=[POSREF].concat(ALT);
  DATA.forEach((d,i)=>{
    const x=LAB+i*SLOT+(SLOT-CW)/2; let acc=0;
    order.forEach(b=>{
      const v=d["pct_"+b]; if(v<=0) return;
      const y=PT+BH*acc/100, h=Math.max(0.3,BH*v/100);
      s+="<rect x='"+x+"' y='"+y+"' width='"+CW+"' height='"+h+"' fill='"+(b===POSREF?REFCOL:COLORS[b])+"'>"+
         "<title>"+d.sample+"  "+POS+"  "+b+"  "+f4(v)+"%</title></rect>";
      acc+=v;
    });
    s+="<text x='"+(x+CW/2)+"' y='"+(H-8)+"' font-size='9.5' text-anchor='middle' fill='#5a6a76'>"+d.label+"</text>";
  });
  s+="<line x1='"+LAB+"' y1='"+(PT+BH)+"' x2='"+(W-12)+"' y2='"+(PT+BH)+"' stroke='#9aa7b0' stroke-width='1'/>";
  s+="<text x='"+(LAB-9)+"' y='"+(PT+BH/2+4)+"' font-size='10' text-anchor='end' fill='#6b7a88'>0–100%</text>";
  document.getElementById("overviewBox").innerHTML=s+"</svg>";
})();

/* ② 非参考碱基频率放大主图：分组细柱 + 全部数值 + 背景线 */
(function renderStack(){
  const n=DATA.length, LAB=64, SLOT=42, BW=7, GAP=1.8, GW=ALT.length*BW+(ALT.length-1)*GAP;
  const H=340, PT=20, PB=58, ph=H-PT-PB, W=LAB+n*SLOT+20;
  const Y=v=>PT+ph*(1-v/YMAX);
  let s="<svg width='"+W+"' height='"+H+"' xmlns='http://www.w3.org/2000/svg'>";
  const NT=Math.round(YMAX/STEP);
  for(let g=0; g<=NT; g++){ const v=g*STEP, y=Y(v);
    s+="<line x1='"+LAB+"' y1='"+y+"' x2='"+(W-12)+"' y2='"+y+"' stroke='#f0f3f5'/>";
    s+="<text x='"+(LAB-9)+"' y='"+(y+4)+"' font-size='10' text-anchor='end' fill='#5a6a76'>"+f2(v)+"</text>"; }
  if(NOISE<=YMAX){ const yn=Y(NOISE);
    s+="<line x1='"+LAB+"' y1='"+yn+"' x2='"+(W-12)+"' y2='"+yn+"' stroke='#d1495b' stroke-width='1.2' stroke-dasharray='6 4'/>";
    s+="<text x='"+(LAB-9)+"' y='"+(yn-4)+"' font-size='9.5' text-anchor='end' fill='#d1495b'>"+f2(NOISE)+"</text>"; }
  s+="<line x1='"+LAB+"' y1='"+PT+"' x2='"+LAB+"' y2='"+(PT+ph)+"' stroke='#9aa7b0' stroke-width='1'/>";
  s+="<line x1='"+LAB+"' y1='"+(PT+ph)+"' x2='"+(W-12)+"' y2='"+(PT+ph)+"' stroke='#9aa7b0' stroke-width='1'/>";
  DATA.forEach((d,i)=>{
    const gx=LAB+i*SLOT+(SLOT-GW)/2, cx0=LAB+i*SLOT+SLOT/2;
    ALT.forEach((b,j)=>{
      const v=altOf(d,b), x=gx+j*(BW+GAP), cx=x+BW/2;
      if(v>0){
        const y=Y(v), h=ph*v/YMAX;
        s+="<rect x='"+x+"' y='"+y+"' width='"+BW+"' height='"+h+"' fill='"+COLORS[b]+"'>"+
           "<title>"+d.sample+"  "+POS+"  "+b+"  "+f4(v)+"%  ("+d[b]+"/"+d.depth+" reads)</title></rect>";
        s+="<text x='"+cx+"' y='"+(y-3)+"' font-size='7.5' fill='#41505e' "+
           "transform='rotate(-90 "+cx+" "+(y-3)+")'>"+f2(v)+"</text>";
      }else{
        s+="<circle cx='"+cx+"' cy='"+(PT+ph)+"' r='2.1' fill='#fff' stroke='#9aa7b0' stroke-width='1'>"+
           "<title>"+d.sample+"  "+POS+"  "+b+"  0（未检出）</title></circle>";
      }
    });
    s+="<text x='"+cx0+"' y='"+(H-36)+"' font-size='10' text-anchor='middle' fill='#33414e'>"+d.label+"</text>";
    s+="<text x='"+cx0+"' y='"+(H-22)+"' font-size='8.5' text-anchor='middle' fill='#1565c0'>Σ"+f2(altSum(d))+"</text>";
  });
  s+="<text x='"+(LAB-42)+"' y='"+(PT+ph/2)+"' font-size='12' fill='#33414e' text-anchor='middle' "+
     "transform='rotate(-90 "+(LAB-42)+" "+(PT+ph/2)+")'>非参考碱基占比 %</text>";
  s+="<text x='"+(LAB+n*SLOT/2)+"' y='"+(H-5)+"' font-size='11.5' fill='#33414e' text-anchor='middle'>样本编号（"+DATA[0].label+"–"+DATA[n-1].label+"） · 蓝色 Σ 为该样本非参考碱基合计 %</text>";
  document.getElementById("stackBox").innerHTML=s+"</svg>";
})();

/* ③ 数值明细：全部碱基占比（2 位小数），零值显式标注 */
(function renderTable(){
  let h="<table class='dt'><thead><tr><th>样本</th>";
  ALT.forEach(b=>h+="<th><span class='sw' style='background:"+COLORS[b]+"'></span>"+b+"</th>");
  h+="<th>非参考合计</th><th>"+POSREF+"（参考）</th><th>depth</th></tr></thead><tbody>";
  DATA.forEach(d=>{
    h+="<tr><td class='s'>"+d.sample+"</td>";
    ALT.forEach(b=>{ const v=altOf(d,b);
      h+=v>0?"<td title='"+f4(v)+"% ("+d[b]+"/"+d.depth+")'>"+f2(v)+"</td>"
            :"<td class='zero' title='0（未检出）'>—</td>"; });
    h+="<td class='tot'>"+f2(altSum(d))+"</td><td>"+f2(d["pct_"+POSREF])+"</td><td>"+d.depth+"</td></tr>";
  });
  document.getElementById("tableBox").innerHTML=h+"</tbody></table>";
})();
</script>
</body>
</html>
"""


def sample_label(sample):
    m = re.search(r"(\d+)\s*$", sample)
    return m.group(1) if m else sample


def parse_positions(spec):
    """解析重点编辑位置：支持单个 bp、逗号分隔多点、以及 a-b 连续段。

    例：'799' / '799,818' / '795-805,818' -> 排序去重后的整数列表。
    """
    out = []
    for part in str(spec).split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    if not out:
        raise SystemExit("[x] --pos 未给出有效的重点编辑位置")
    return sorted(set(out))


def cluster_positions(positions, gap):
    """按间距把编辑位点聚类：相邻间距 ≤ gap 归为「同一段连续编辑」。

    返回 [[p,...], ...]；用于区分「一段连续编辑」与「多个相距较远的独立编辑位点」。
    """
    clusters = [[positions[0]]]
    for p in positions[1:]:
        if p - clusters[-1][-1] <= gap:
            clusters[-1].append(p)
        else:
            clusters.append([p])
    return clusters


def main():
    ap = argparse.ArgumentParser(description="聚焦区间碱基热图 / indel 折线 / 指定位点跨样本非参考碱基频率放大图")
    ap.add_argument("--result", default=CONFIG_RESULT, help="含 <sample>/<sample>.coverage.tsv 的结果目录")
    ap.add_argument("--ref", default=CONFIG_REF, help="参考 FASTA")
    ap.add_argument("--start", type=int, default=None, help="区间起点（1-based 含）；不给则由 --pos/--pad 推导")
    ap.add_argument("--end", type=int, default=None, help="区间终点（1-based 含）；不给则由 --pos/--pad 推导")
    ap.add_argument("--pos", default=str(CONFIG_POS),
                    help="重点编辑位置，支持单个/逗号分隔多点/a-b 连续段，如 '799' 或 '799,818'")
    ap.add_argument("--pad", type=int, default=CONFIG_PAD,
                    help="以重点编辑位置为中心的窗口半径 bp，前后各 pad（默认 21）")
    ap.add_argument("--cluster-gap", type=int, default=CONFIG_CLUSTER_GAP,
                    help="相邻编辑位点间距 ≤ 此值归为同一段连续编辑（默认 2×pad=42）")
    ap.add_argument("--outdir", default=None, help="输出目录（默认 <result>/focus）")
    args = ap.parse_args()

    outdir = args.outdir or os.path.join(args.result, "focus")
    os.makedirs(outdir, exist_ok=True)

    chrom, ref_seq = load_reference(args.ref)
    positions = parse_positions(args.pos)
    pos = positions[0]                       # 主关注位点：★ / 金框 / 跨样本放大图
    gap = args.cluster_gap if args.cluster_gap > 0 else 2 * args.pad
    clusters = cluster_positions(positions, gap)

    # 区间推导：显式 --start/--end 优先；否则以编辑位点簇为中心 ±pad
    explicit_region = args.start is not None and args.end is not None
    if explicit_region:
        start, end = args.start, args.end
    else:
        start = max(1, min(positions) - args.pad)
        end = min(len(ref_seq), max(positions) + args.pad)
    if not (1 <= start <= end <= len(ref_seq)):
        raise SystemExit(f"[x] 区间 {start}-{end} 超出参考长度 {len(ref_seq)}")
    args.start, args.end = start, end       # 供下方模板/读数统一使用
    if not (args.start <= pos <= args.end):
        print(f"[!] 关注位点 {pos} 不在区间 {args.start}-{args.end} 内，跨样本放大图仍会生成")
    multi_sections = (len(clusters) > 1 and not explicit_region)
    if multi_sections:
        print(f"[i] 检测到 {len(clusters)} 个独立编辑簇 {[ (c[0], c[-1]) for c in clusters ]}，按簇分节出图")
    pos_ref = ref_seq[pos - 1]
    args.pos = pos

    samples = find_samples(args.result)
    if not samples:
        raise SystemExit(f"[x] 在 {args.result} 下没找到任何 <sample>.coverage.tsv，请先跑 amplicon_longread.py")

    def mapbar_html(st):
        if not st:
            return '<span class="k">未找到该样本的 mapping 统计</span>'
        cell = lambda lab, val: ('<span class="item"><span class="k">%s</span> <b>%s</b></span>'
                                 % (lab, val))
        return (cell("总 reads", st["total_reads"]) + cell("mapped", st["mapped"]) +
                cell("有效 reads", st["valid"]) +
                cell("有效率", st["valid_pct"] + "%" if st["valid_pct"] else "—") +
                cell("平均深度", st["mean_depth"] + "×" if st["mean_depth"] else "—") +
                cell("SNV", st["snv"]) + cell("INS", st["ins"]) + cell("DEL", st["del"]))

    def write_report(sample, start, end, center_pos, mapbar, qcbar, suffix=""):
        """渲染一份完整的单节聚焦报告（TSV + HTML），suffix 用于分节编号。"""
        cov = os.path.join(args.result, sample, sample + ".coverage.tsv")
        region = region_records(read_region(cov, start, end), ref_seq, start, end)
        tsv = os.path.join(outdir, sample + ".focus" + suffix + ".tsv")
        with open(tsv, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["pos", "ref", "depth"] + list(BASES) +
                       ["pct_" + b for b in BASES] + ["del", "ins", "pct_del", "pct_ins"])
            for r in region:
                w.writerow([r["pos"], r["ref"], r["depth"]] + [r[b] for b in BASES] +
                           [f"{r['pct_' + b]:.4f}" for b in BASES] +
                           [r["del"], r["ins"], f"{r['pct_del']:.4f}", f"{r['pct_ins']:.4f}"])
        html = (SAMPLE_HTML
                .replace("__MAPBAR__", mapbar)
                .replace("__QCBAR__", qcbar)
                .replace("__SAMPLE__", sample)
                .replace("__CHROM__", chrom)
                .replace("__START__", str(start))
                .replace("__END__", str(end))
                .replace("__POSREF__", ref_seq[center_pos - 1])
                .replace("__POS__", str(center_pos))
                .replace("__J_SAMPLE__", json.dumps(sample))
                .replace("__J_CHROM__", json.dumps(chrom))
                .replace("__J_START__", str(start))
                .replace("__J_END__", str(end))
                .replace("__J_POS__", str(center_pos))
                .replace("__J_ROWS__", json.dumps(region, ensure_ascii=False))
                .replace("__J_COLORS__", json.dumps(COLORS))
                .replace("__J_C0__", json.dumps(list(CMAP_LO)))
                .replace("__J_C1__", json.dumps(list(CMAP_HI))))
        with open(os.path.join(outdir, sample + ".focus" + suffix + ".html"), "w", encoding="utf-8") as fh:
            fh.write(html)
        return region

    NAV_HTML = """<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8"><title>__SAMPLE__ · 分节聚焦报告</title>
<style>
body{font-family:system-ui,-apple-system,sans-serif;margin:24px;color:#1f2d3d;line-height:1.6}
h1{font-size:20px;font-weight:500}.tag{font-size:12px;color:#5a6a76;margin-left:10px}
.sub{font-size:13px;color:#5a6a76;margin:6px 0 14px}
.mapbar{display:flex;flex-wrap:wrap;gap:8px 14px;background:#f4f7f9;border:1px solid #dde5ea;border-radius:8px;padding:10px 14px;font-size:12px;margin:10px 0}
.mapbar .k{color:#5a6a76}h2{font-size:16px;font-weight:500;margin:18px 0 8px}
ul{padding-left:20px}li{margin:6px 0}a{color:#1565c0;text-decoration:none}
</style></head><body>
<h1>__SAMPLE__<span class="tag">__N_CLUSTERS__ 个独立编辑簇 · 分节报告</span></h1>
<div class="sub">并集区间 __CHROM__:__START__-__END__ · 主关注位点 __POS__（参考 __POSREF__） · <a href="index.html">返回汇总</a></div>
<div class="mapbar">__MAPBAR__</div>
<details class="qcbox"><summary>QC / 运行参数（本次实际生效，来自 stats.txt）</summary><div>__QCBAR__</div></details>
<h2>按编辑簇选择分节（每节独立热图 + indel 折线 + 逐位点明细）</h2>
<ul>__LINKS__</ul>
<p class="sub">并集总表：<a href="__SAMPLE__.focus.tsv">__SAMPLE__.focus.tsv</a>；各节 TSV 与节文件同前缀 <code>.focus.c{k}</code>。</p>
</body></html>
"""

    sections = ([(max(1, c[0] - args.pad), min(len(ref_seq), c[-1] + args.pad), c[0], k)
                 for k, c in enumerate(clusters, 1)] if multi_sections else [])

    stack = []
    for s in samples:
        st = load_mapping_stats(args.result, s)
        mapbar = mapbar_html(st)
        qcbar = render_qcbar(load_qc_params(args.result, s))
        union_region = write_report(s, args.start, args.end, pos, mapbar, qcbar, "")
        if sections:
            links = "\n".join(
                f'  <li><a href="{s}.focus.c{k}.html">编辑簇 {k} · {chrom}:{a}-{b}</a>'
                f' · 关注位点 {p}（参考 {ref_seq[p - 1]}） · {b - a + 1} 位点</li>'
                for a, b, p, k in sections)
            nav = (NAV_HTML
                   .replace("__SAMPLE__", s)
                   .replace("__N_CLUSTERS__", str(len(sections)))
                   .replace("__CHROM__", chrom)
                   .replace("__START__", str(args.start))
                   .replace("__END__", str(args.end))
                   .replace("__POS__", str(pos))
                   .replace("__POSREF__", pos_ref)
                   .replace("__MAPBAR__", mapbar)
                   .replace("__QCBAR__", qcbar)
                   .replace("__LINKS__", links))
            with open(os.path.join(outdir, s + ".focus.html"), "w", encoding="utf-8") as fh:
                fh.write(nav)
            for a, b, p, k in sections:
                write_report(s, a, b, p, mapbar, qcbar, f".c{k}")

        # 收集主关注位点数据用于跨样本放大视图
        pr = next((r for r in union_region if r["pos"] == pos), None)
        if pr is None:
            cov = os.path.join(args.result, s, s + ".coverage.tsv")
            pr = region_records(read_region(cov, pos, pos), ref_seq, pos, pos)[0]
        if pr is not None:
            entry = {"sample": s, "label": sample_label(s), "depth": pr["depth"]}
            for b in BASES:
                entry[b] = pr[b]
                entry["pct_" + b] = round(pr["pct_" + b], 4)
            stack.append(entry)

    cluster_note = ""
    if sections:
        desc = "；".join(f"簇{k} {c[0]}-{c[-1]}（分节 {max(1, c[0] - args.pad)}-{min(len(ref_seq), c[-1] + args.pad)}）"
                        for k, c in enumerate(clusters, 1))
        cluster_note = (f'<div class="axisnote">[i] 检测到 {len(clusters)} 个独立编辑簇：{desc}。'
                        f'每样本报告已按簇分节展示，本跨样本放大图以主关注位点 {pos} 为准。</div>')
    links = "\n".join(
        f'  <li><a href="{s}.focus.html" target="_blank">{s}</a></li>' for s in samples)
    index = (INDEX_HTML
             .replace("__CHROM__", chrom)
             .replace("__START__", str(args.start))
             .replace("__END__", str(args.end))
             .replace("__POSREF__", pos_ref)
             .replace("__POS__", str(pos))
             .replace("__CLUSTER_NOTE__", cluster_note)
             .replace("__LINKS__", links)
             .replace("__J_CHROM__", json.dumps(chrom))
             .replace("__J_POS__", str(pos))
             .replace("__J_POSREF__", json.dumps(pos_ref))
             .replace("__J_STACK__", json.dumps(stack, ensure_ascii=False))
             .replace("__J_COLORS__", json.dumps(COLORS)))
    with open(os.path.join(outdir, "index.html"), "w", encoding="utf-8") as fh:
        fh.write(index)

    print(f"[ok] 区间 {chrom}:{args.start}-{args.end}，关注位点 {pos}（参考 {pos_ref}）")
    if sections:
        print(f"[ok] {len(samples)} 份样本分节导航 + {len(samples) * len(sections)} 份编辑簇分节报告")
    else:
        print(f"[ok] {len(samples)} 份样本聚焦报告")
    print(f"[ok] 1 份跨样本 {pos} 非参考碱基频率放大图 -> {outdir}")
    print(f"[ok] 汇总入口：{os.path.join(outdir, 'index.html')}")


if __name__ == "__main__":
    main()
