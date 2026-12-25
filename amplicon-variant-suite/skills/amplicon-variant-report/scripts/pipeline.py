#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""扩增子分析统一调度器。

自动发现并执行分析模块：
  1. 以 modules.json 的 modules 列表为主顺序（可控制 enabled / desc）；
  2. analysis_modules/ 下未登记、且不以 _ 开头的 .py 文件自动追加到末尾执行。

因此「增加一个新分析功能」= 往 analysis_modules/ 放一个遵循数据契约的 .py 文件，
可选地在 modules.json 登记；本文件无需修改。

用法：
  python pipeline.py --list
  python pipeline.py --result <结果目录> --ref <参考.fasta> \
      --start 769 --end 829 --pos 799
  python pipeline.py --fq <rawdata目录> --result <新结果目录> --ref <参考.fasta>
  python pipeline.py --only focus_report --result <结果目录> --ref <参考.fasta>
  python pipeline.py --set min_vaf=0.02 --result <结果目录> --ref <参考.fasta>
"""
import argparse
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REGISTRY = os.path.join(HERE, "modules.json")
MODDIR = os.path.join(HERE, "analysis_modules")

# 已知 ctx 顶层键；--set 里出现这些键时直接覆盖，其余进入 ctx["extra"]
KNOWN = {
    "result", "ref", "fq", "fq2", "aln", "start", "end", "pos", "pad",
    "cluster_gap", "outdir", "platform", "qc", "threads",
}

# 全流水线默认值唯一来源：命令行参数优先，模块一律从 ctx 取，不要各自硬编码。
# 换参考序列 / 换重点编辑位置 / 重划聚焦区间时只改这里的调用参数，无需改模块。
# start/end 留空 => 由核心脚本按 pos 与 pad 自动推导（pos±pad）。
DEFAULTS = {
    "start": None,
    "end": None,
    "pos": "799",
    "pad": 21,
    "cluster_gap": 42,
    "platform": "illumina",
    "qc": "min_len=150,mapq=20,bq=10,aln_frac=0.5,softclip=0.5",
    "threads": 4,
}


def load_registry():
    if not os.path.exists(REGISTRY):
        return {"version": 1, "modules": []}
    with open(REGISTRY, encoding="utf-8") as fh:
        return json.load(fh)


def discover(reg):
    """返回 [(id, 绝对路径, desc, enabled, 是否自动发现)]。"""
    out, seen = [], set()
    for m in reg.get("modules", []):
        rel = m.get("file", "")
        path = os.path.join(HERE, rel)
        mid = m.get("id") or os.path.splitext(os.path.basename(rel))[0]
        out.append((mid, path, m.get("desc", ""), bool(m.get("enabled", True)), False))
        seen.add(os.path.basename(rel))
    if os.path.isdir(MODDIR):
        for fn in sorted(os.listdir(MODDIR)):
            if not fn.endswith(".py") or fn.startswith("_") or fn in seen:
                continue
            out.append((fn[:-3], os.path.join(MODDIR, fn), "(未注册 · 自动发现)", True, True))
            seen.add(fn)
    return out


def load_module(path, mid):
    spec = importlib.util.spec_from_file_location("amod_" + mid, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_parser():
    ap = argparse.ArgumentParser(
        description="扩增子分析模块调度器（自动发现 analysis_modules/）",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--list", action="store_true", help="列出所有分析模块后退出")
    ap.add_argument("--only", default="", help="只运行指定模块 id（逗号分隔）")
    ap.add_argument("--keep-going", action="store_true", help="某模块失败时继续执行后续模块")
    ap.add_argument("--result", default="", help="结果目录（coverage.tsv 所在；step1 输出、step2 输入）")
    ap.add_argument("--ref", default="", help="参考序列 FASTA")
    ap.add_argument("--fq", default="", help="FASTQ 目录/文件/glob；给了才执行比对模块")
    ap.add_argument("--fq2", default="", help="双端 R2（单样本模式）")
    ap.add_argument("--aln", default="", help="已有 SAM/BAM，跳过 FASTQ 比对")
    ap.add_argument("--start", type=int, default=None, help="聚焦区间起点（1-based）；不给则按 --pos/--pad 推导")
    ap.add_argument("--end", type=int, default=None, help="聚焦区间终点（1-based，含）；不给则按 --pos/--pad 推导")
    ap.add_argument("--pos", default=str(DEFAULTS["pos"]),
                    help="重点编辑位置，支持单个/逗号分隔多点/a-b 连续段，如 '799' 或 '799,818'")
    ap.add_argument("--pad", type=int, default=DEFAULTS["pad"], help="以编辑位置为中心的窗口半径 bp（默认 21）")
    ap.add_argument("--cluster-gap", type=int, default=DEFAULTS["cluster_gap"],
                    help="相邻编辑位点间距 ≤ 此值归为同一段连续编辑（默认 42）")
    ap.add_argument("--outdir", default="", help="报告输出目录，默认 <result>/focus")
    ap.add_argument("--platform", default=DEFAULTS["platform"])
    ap.add_argument("--qc", default=DEFAULTS["qc"])
    ap.add_argument("--threads", type=int, default=DEFAULTS["threads"])
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="注入自定义参数到 ctx.extra（可重复；已知键则覆盖顶层）")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    reg = load_registry()
    mods = discover(reg)

    if args.list:
        print("已注册/发现的分析模块（按执行顺序）：")
        print("%-4s %-22s %-8s %s" % ("序号", "id", "启用", "说明"))
        for i, (mid, path, desc, enabled, auto) in enumerate(mods, 1):
            tag = "是" if enabled else "否"
            if auto:
                tag += "(自动)"
            print("%-4d %-22s %-8s %s" % (i, mid, tag, desc))
        print("\n共 %d 个模块；注册表：%s" % (len(mods), REGISTRY))
        return 0

    result = args.result or os.path.join(os.getcwd(), "result")
    outdir = args.outdir or os.path.join(result, "focus")
    ctx = {
        "script_dir": HERE,
        "result": result,
        "ref": args.ref,
        "fq": args.fq,
        "fq2": args.fq2,
        "aln": args.aln,
        "start": args.start,
        "end": args.end,
        "pos": args.pos,
        "pad": args.pad,
        "cluster_gap": args.cluster_gap,
        "outdir": outdir,
        "platform": args.platform,
        "qc": args.qc,
        "threads": args.threads,
        "defaults": dict(DEFAULTS),
        "extra": {},
    }
    for item in args.set:
        if "=" not in item:
            print("[!] 忽略无效的 --set：%s（需 KEY=VALUE）" % item, file=sys.stderr)
            continue
        k, v = item.split("=", 1)
        if k in KNOWN:
            ctx[k] = v
        else:
            ctx["extra"][k] = v

    only = set(x.strip() for x in args.only.split(",") if x.strip())
    print("[pipeline] result=%s  outdir=%s  ref=%s" % (result, outdir, args.ref or "(未给)"))
    if ctx["start"] is not None and ctx["end"] is not None:
        region_desc = "%s-%s（显式指定）" % (ctx["start"], ctx["end"])
    else:
        region_desc = "由 --pos/--pad 自动推导"
    print("[pipeline] 重点编辑位置 %s  中心窗口 ±%s bp  区间 %s"
          % (ctx["pos"], ctx["pad"], region_desc))
    if ctx["extra"]:
        print("[pipeline] 自定义参数 %s" % ctx["extra"])

    summary, failed = [], 0
    for mid, path, desc, enabled, auto in mods:
        if only and mid not in only:
            continue
        if not enabled:
            print("[SKIP] %s（注册表已禁用）" % mid)
            continue
        if not os.path.exists(path):
            print("[FAIL] %s：模块文件不存在 %s" % (mid, path))
            failed += 1
            if not args.keep_going:
                break
            continue
        try:
            mod = load_module(path, mid)
        except Exception as exc:
            print("[FAIL] %s：加载失败 %s" % (mid, exc))
            failed += 1
            if not args.keep_going:
                break
            continue
        needs = getattr(mod, "NEEDS", [])
        missing = [k for k in needs if not ctx.get(k)]
        if missing:
            print("[SKIP] %s：缺少参数 %s" % (mid, ", ".join(missing)))
            continue
        label = getattr(mod, "NAME", mid)
        print("\n[RUN ] %s — %s" % (label, getattr(mod, "DESC", desc)))
        try:
            r = mod.run(ctx) or {}
            ok = bool(r.get("ok", False))
            print("      %s %s" % ("[OK]" if ok else "[WARN]", r.get("message", "")))
            for o in r.get("outputs", []):
                print("      -> %s" % o)
            summary.append((label, "OK" if ok else "WARN"))
            if not ok:
                failed += 1
        except Exception as exc:
            print("      [FAIL] %s" % exc)
            summary.append((label, "FAIL"))
            failed += 1
            if not args.keep_going:
                break

    print("\n[pipeline] 汇总：")
    for label, st in summary:
        print("   %-24s %s" % (label, st))
    print("[pipeline] 完成，失败/警告 %d 项" % failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
