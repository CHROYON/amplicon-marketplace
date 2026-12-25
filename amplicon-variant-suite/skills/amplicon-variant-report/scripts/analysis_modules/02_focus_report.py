"""模块 02：聚焦区间可视化报告。

包装核心脚本 amplicon_focus_report.py：
以重点编辑位置（--pos）为中心、前后各 --pad bp 的碱基热图 + indel 折线图，
以及该位点的跨样本非参考碱基频率放大图。start/end 留空时由核心脚本自动推导。
"""
import os
import subprocess
import sys

NAME = "focus_report"
DESC = "聚焦区间碱基热图 / indel 折线图 / 关注位点跨样本非参考碱基频率放大图"
NEEDS = ["result", "ref"]


def run(ctx):
    script = os.path.join(ctx["script_dir"], "amplicon_focus_report.py")
    d = ctx.get("defaults", {})          # 默认值唯一来源在 pipeline.DEFAULTS
    pos = ctx.get("pos", d.get("pos"))
    if pos is None:
        return {"ok": False, "outputs": [],
                "message": "缺少 --pos 重点编辑位置（应由 pipeline 注入或命令行指定）"}
    cmd = [
        sys.executable, script,
        "--result", ctx["result"],
        "--ref", ctx["ref"],
        "--pos", str(pos),
        "--pad", str(ctx.get("pad", d.get("pad", 21))),
        "--cluster-gap", str(ctx.get("cluster_gap", d.get("cluster_gap", 42))),
        "--outdir", ctx["outdir"],
    ]
    # 显式给了区间才透传；否则让核心脚本按 pos/pad 推导
    start, end = ctx.get("start"), ctx.get("end")
    if start is not None and end is not None:
        cmd += ["--start", str(start), "--end", str(end)]
    subprocess.run(cmd, check=True)
    return {"ok": True, "outputs": [ctx["outdir"]], "message": "聚焦报告已输出 → %s" % ctx["outdir"]}
