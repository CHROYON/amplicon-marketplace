"""模块 01：比对并逐位点计数。

包装核心脚本 amplicon_longread.py。
- 未提供 --fq（且未给 --aln）时跳过，沿用已有的 coverage.tsv；
- 从 FASTQ 出发时依赖 bowtie2 在 PATH，不需要 samtools。
"""
import os
import subprocess
import sys

NAME = "align_count"
DESC = "比对 FASTQ 并逐位点计数（产出 coverage.tsv）；未提供 --fq 时跳过"
NEEDS = []


def run(ctx):
    script = os.path.join(ctx["script_dir"], "amplicon_longread.py")
    fq = ctx.get("fq")
    aln = ctx.get("aln")
    ref = ctx.get("ref")
    result = ctx.get("result")

    if not fq and not aln:
        return {
            "ok": True,
            "outputs": [],
            "message": "未提供 --fq/--aln，跳过比对（沿用现有 coverage.tsv）",
        }
    if not ref:
        return {"ok": False, "outputs": [], "message": "需要 --ref 参考序列才能比对"}

    d = ctx.get("defaults", {})          # 默认值唯一来源在 pipeline.DEFAULTS
    cmd = [
        sys.executable, script,
        "--ref", ref,
        "--outdir", result,
        "--platform", str(ctx.get("platform", d.get("platform", "illumina"))),
        "--qc", str(ctx.get("qc") or d.get("qc") or ""),
        "--threads", str(ctx.get("threads", d.get("threads", 4))),
    ]
    if fq:
        cmd += ["--fq", fq]
    if aln:
        cmd += ["--aln", aln]
    if ctx.get("fq2"):
        cmd += ["--fq2", ctx["fq2"]]

    subprocess.run(cmd, check=True)
    return {"ok": True, "outputs": [result], "message": "比对与逐位点计数完成 → %s" % result}
