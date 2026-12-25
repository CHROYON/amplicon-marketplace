#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# noinspection SpellCheckingInspection
"""amplicon_longread.py — amplicon 变异分析（二代双端 / 三代长读）

流程对应 "Call Variants for Amplicon-seq"（bowtie2 -> samtools -> mpileup -> awk），
在保持同样输出口径的前提下补上四件事：

    1. 质控过滤      读段级（长度/质量/MAPQ/在靶/重叠去重）+ 碱基级（BQ）
    2. mapping 统计  总 reads / mapped / primary / **有效 mapping reads**
    3. indel 检测    直接遍历 CIGAR，给出位置、长度、序列、支持 reads 与 VAF
    4. 可视化        零依赖自绘 SVG，汇总成一份 HTML 报告

二代 / 三代自动切换默认参数：
    --platform illumina 或给了 --fq2  -> 短读：min_len 50、BQ 13、aln_frac 0.8、
                                        softclip 0.3、不做扩增子覆盖度过滤、双端重叠去重
    --platform ont/pb/hifi            -> 长读：min_len 按 contig 自适应、BQ 7、
                                        要求覆盖扩增子 ≥50%、不做重叠去重

与原流程的对应关系：
    bowtie2-build --offrate 0 ref.fa ref   -> 有 bowtie2-build 时自动建索引（minimap2 无需索引）
    bowtie2 -x ref -1/-2 ... -S out.sam    -> --fq/--fq2（双端）或 --fq（单端长读）
    samtools sort / index                  -> 有 samtools 时自动 sort，--index 建 .bai（供 IGV/区间查询）
    samtools mpileup -d 1000000 -r region  -> --region，且不设深度上限
    awk 统计碱基频率                        -> <sample>.variantFrq.txt（分母口径一致）

仅用标准库：不依赖 pysam / numpy / matplotlib。

用法
----
    # 三代长读（单端）
    python amplicon_longread.py --fq reads.fastq.gz --ref ref.fa --outdir out --platform ont

    # 二代双端（走 bowtie2，重叠区自动去重）
    python amplicon_longread.py --fq R1.fq.gz --fq2 R2.fq.gz --ref ref.fa \
        --outdir out --platform illumina --index

    # 已有比对结果（.bam / .sam 均可，单机零依赖）
    python amplicon_longread.py --aln sample.sorted.bam --ref ref.fa --outdir out

    # 一行调质控（显式参数仍可单独覆盖），运行后打印质控漏斗
    python amplicon_longread.py --aln s.bam --ref ref.fa --outdir out \
        --qc "min_len=150,mapq=20,bq=10,amp_cov=0.5"

    # 只统计某个区间（可写多个，逗号分隔或重复 -r）
    python amplicon_longread.py --aln s.bam --ref ref.fa --region chr1:1-800,chr1:1000-1800

    # 批量：目录 / 通配符 / 列表文件都可以
    python amplicon_longread.py --aln "data/*.bam" --ref ref.fa --outdir out
"""

from __future__ import annotations

# ==========================================================================
#  可编辑配置区：留空则用命令行参数；填了就当默认值（命令行仍然优先）
#  适合在 PyCharm 里直接改这里然后点运行
# ==========================================================================
CONFIG_REF = [r"E:\data\amplicons.fa"]  # 参考 FASTA，例: r"E:\data\amplicons.fa"
CONFIG_REGIONS = []      # 变异区间，可多条，例: ["chr1:1-800", "chr2:1-600"]；空=整个参考
CONFIG_INPUTS = [r"E:\data\rawdata"]       # 输入，可多个/通配符/目录/列表文件，例: [r"E:\data\*.bam"]
CONFIG_OUTDIR = "result"  # 输出目录
CONFIG_QC = "min_len=150,mapq=20,bq=10,aln_frac=0.5,softclip=0.5"           # 质控一行配置，例: "min_len=150,mapq=20,bq=10"
CONFIG_PLATFORM = "illumina"   # "illumina" / "ont" / "pb" / "hifi"；None=自动判断
# ==========================================================================

import argparse
import bisect
import copy
import glob
import gzip
import html
import math
import os
import re
import shutil
import statistics
import struct
import subprocess
import sys
import zlib
from collections import Counter, deque
from typing import Any, NamedTuple, Optional, cast


# --------------------------------------------------------------------------
# 常量
# --------------------------------------------------------------------------

BASES = "ACGTN"
BIDX = {b: i for i, b in enumerate(BASES)}
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

# BAM 4-bit 编码 -> 碱基
BAM_SEQ = "=ACMGRSVTWYHKDBN"

# 默认丢弃：unmapped(0x4) / secondary(0x100) / QC-fail(0x200) / duplicate(0x400) / supplementary(0x800)
DEFAULT_DROP_FLAG = 0x4 | 0x100 | 0x200 | 0x400 | 0x800


class Alignment(NamedTuple):
    """一条比对记录。用具名字段代替 dict，避免类型推断把 qname/chrom 当成不可哈希的联合类型。"""

    qname: str
    flag: int
    chrom: str          # 参考上的 contig 名，一定是字符串（可哈希）
    pos0: int           # 0-based 左端
    mapq: int
    cigar: list         # [(长度, 操作字符), ...]
    seq: str
    qual: Optional[str]  # None 表示 BAM 里没有质量字符串


PALETTE = {
    "A": "#2f7d32",
    "C": "#1565c0",
    "G": "#ef6c00",
    "T": "#c62828",
    "N": "#9e9e9e",
    "ins": "#6a1b9a",
    "del": "#00838f",
    "grid": "#e0e0e0",
    "axis": "#616161",
    "text": "#263238",
}


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------
# 小工具
# --------------------------------------------------------------------------


import gzip

def open_text(path: str):
    """按扩展名自动解压的文本读取。"""
    if isinstance(path, list):
        path = path[0]
    if not isinstance(path, str):
        raise TypeError(f"path 类型错误: {type(path)}")

    if path.lower().endswith((".gz", ".gzip")):
        return gzip.open(path, mode="rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")

import os, glob

def expand_inputs(paths, exts=(".bam", ".fasta", ".fa", ".fq", ".fastq", ".gz")):
    if isinstance(paths, str):
        paths = [paths]
    files = []
    for p in paths:
        if os.path.isdir(p):
            files.extend(glob.glob(os.path.join(p, "*")))
        else:
            files.extend(glob.glob(p))
    return [f for f in files if os.path.isfile(f)
            and f.lower().endswith(exts)]
def which(name: str):
    return shutil.which(name)


def parse_region(text: str):
    """'chr1:1-3000' -> ('chr1', 1, 3000)；也接受 'chr1'。"""
    if not text:
        return None
    if ":" not in text:
        return text, 1, None
    chrom, rng = text.split(":", 1)
    if "-" in rng:
        a, b = rng.split("-", 1)
        return chrom, int(a.replace(",", "")), int(b.replace(",", ""))
    return chrom, int(rng.replace(",", "")), None


def parse_regions(value):
    """一个或多个区间 -> [(chrom, start, end)]。

    支持 "chr1:1-800"、"chr1:1-800,chr2:1-600"、["chr1:1-800", ...]，
    也支持重复传 --region。start/end 为 None 时按整个 contig 处理。
    """
    if not value:
        return []
    items = value if isinstance(value, (list, tuple)) else re.split(r"[,;]", value)
    out = []
    for it in items:
        for piece in re.split(r"[,;]", str(it)):
            piece = piece.strip()
            if piece:
                out.append(parse_region(piece))
    return out


def build_windows(regions, seqs, order):
    """{chrom: [(start, end), ...]}；相邻/重叠区间合并，避免同一位置被计两次。"""
    if not regions:
        return {c: [(1, len(seqs[c]))] for c in order}
    raw = {}
    for chrom, a, b in regions:
        if chrom not in seqs:
            raise SystemExit(f"[x] 参考里没有 {chrom}，可选：{', '.join(order)}")
        start = max(1, a or 1)
        end = min(b or len(seqs[chrom]), len(seqs[chrom]))
        if end < start:
            raise SystemExit(f"[x] 区间 {chrom}:{start}-{end} 无效")
        raw.setdefault(chrom, []).append((start, end))
    merged = {}
    for chrom, spans in raw.items():
        spans.sort()
        out = [list(spans[0])]
        for a, b in spans[1:]:
            if a <= out[-1][1] + 1:
                out[-1][1] = max(out[-1][1], b)
            else:
                out.append([a, b])
        merged[chrom] = [(a, b) for a, b in out]
    # 保持参考顺序
    return {c: merged[c] for c in order if c in merged}


def window_lens(windows):
    """{chrom: [区间长度...]}，用于按扩增子长度自适应读长阈值。"""
    return {c: [b - a + 1 for a, b in spans] for c, spans in windows.items()}


def n50(lengths):
    if not lengths:
        return 0
    total = sum(lengths)
    acc = 0
    for v in sorted(lengths, reverse=True):
        acc += v
        if acc >= total / 2:
            return v
    return lengths[0]


def pct(a, b) -> float:
    """占比（0–100），显式返回 float，避免 IDE 推断成联合类型后格式化告警。"""
    return float(a) / float(b) * 100.0 if b else 0.0


def argval(args, name: str):
    """读 argparse 属性时绕开 PyCharm 的类型窄化（default=None 常被误判成 int/str）。"""
    return getattr(args, name, None)


def nice_ceil(v):
    """把上界抬到 1/2/2.5/5 x 10^k，让刻度好看。"""
    if v <= 0:
        return 1
    exp = 10 ** math.floor(math.log10(v))
    for m in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if v <= m * exp:
            return m * exp
    return 10 * exp


# --------------------------------------------------------------------------
# 质控参数：--qc "min_len=150,mapq=20,bq=10" 一行配置
# --------------------------------------------------------------------------

QC_ALIASES = {
    "min_len": "min_len", "len": "min_len",
    "min_mapq": "min_mapq", "mapq": "min_mapq",
    "min_bq": "min_bq", "bq": "min_bq",
    "min_aln_frac": "min_aln_frac", "aln_frac": "min_aln_frac",
    "max_softclip_frac": "max_softclip_frac", "softclip": "max_softclip_frac",
    "min_amplicon_cov": "min_amplicon_cov", "amp_cov": "min_amplicon_cov",
    "min_meanq": "min_meanq", "meanq": "min_meanq",
    "drop_flag": "drop_flag", "overlap": "overlap",
}

QC_INT_KEYS = {"min_len", "min_mapq", "min_bq"}


def parse_qc_string(text):
    """解析 '--qc "min_len=150,mapq=20,bq=10"'。返回 {参数名: 值}。"""
    spec = {}
    for part in text.replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise SystemExit(f"[x] --qc 的每一项应为 key=value，收到：{part!r}\n"
                             f"    例：--qc \"min_len=150,mapq=20,bq=10\"")
        k, v = (x.strip() for x in part.split("=", 1))
        key = QC_ALIASES.get(k.lower())
        if key is None:
            raise SystemExit(f"[x] --qc 不认识的参数：{k}\n"
                             f"    可用：{', '.join(sorted(set(QC_ALIASES)))}")
        try:
            if key == "overlap":
                spec[key] = v.lower() in ("1", "on", "true", "yes")
            elif key == "drop_flag":
                spec[key] = int(v, 0)
            elif key in QC_INT_KEYS:
                spec[key] = int(v)
            else:
                spec[key] = float(v)
        except ValueError:
            raise SystemExit(f"[x] --qc 参数 {k} 的值无法解析：{v!r}")
    return spec


def apply_qc_spec(args, text):
    """把 --qc 的值填到还没被显式指定的参数上；显式命令行优先。"""
    spec = parse_qc_string(text)
    applied, overridden = [], []
    for k, v in spec.items():
        if getattr(args, k, None) is None:
            setattr(args, k, v)
            applied.append(f"{k}={v}")
        else:
            overridden.append(k)
    log("[qc-config] " + (", ".join(applied) if applied else "无（全部被显式参数覆盖）"))
    if overridden:
        log(f"[qc-config] 被显式参数覆盖：{', '.join(overridden)}")
    return args


# --------------------------------------------------------------------------
# 参考序列
# --------------------------------------------------------------------------


def load_reference(path: str):
    """返回 (顺序列表, {name: 大写序列})。"""
    order, seqs = [], {}
    name, buf = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line[0] == ">":
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                order.append(name)
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    if not seqs:
        raise SystemExit(f"[x] 参考序列为空或格式不对: {path}")
    return order, seqs


def ref_base(seqs, chrom, pos1):
    s = seqs.get(chrom)
    if s is None or pos1 < 1 or pos1 > len(s):
        return "N"
    return s[pos1 - 1]


def low_complexity(seq, pos1, window=7, max_frac=0.8):
    """同聚物/低复杂度判断：局部窗口内单碱基占比 >= max_frac。"""
    if seq is None:
        return False
    lo = max(0, pos1 - 1 - window // 2)
    hi = min(len(seq), pos1 - 1 + window // 2 + 1)
    seg = seq[lo:hi]
    if len(seg) < 3:
        return False
    return Counter(seg).most_common(1)[0][1] / len(seg) >= max_frac


# --------------------------------------------------------------------------
# 比对记录读取：SAM（文本）与 BAM（内置 BGZF 解析）
# --------------------------------------------------------------------------


class _BgzfReader:
    """最小 BGZF 读取器，够 BAM 用。"""

    def __init__(self, fh):
        self.fh = fh
        self.buf = bytearray()
        self.eof = False

    def _block(self):
        hdr = self.fh.read(12)
        if len(hdr) < 12:
            self.eof = True
            return False
        if hdr[0:2] != b"\x1f\x8b":
            raise ValueError("不是 BGZF/BAM 文件")
        xlen = struct.unpack("<H", hdr[10:12])[0]
        extra = self.fh.read(xlen)
        bsize = None
        i = 0
        while i + 4 <= len(extra):
            si1, si2 = extra[i], extra[i + 1]
            slen = struct.unpack("<H", extra[i + 2:i + 4])[0]
            if si1 == 66 and si2 == 67 and slen >= 2:  # 'BC'
                bsize = struct.unpack("<H", extra[i + 4:i + 6])[0]
            i += 4 + slen
        if bsize is None:
            raise ValueError("BGZF 块缺少 BSIZE 字段")
        block_size = cast(int, bsize)
        payload = self.fh.read(block_size + 1 - 12 - xlen)
        self.buf.extend(zlib.decompressobj(-15).decompress(payload))
        return True

    def need(self, n):
        while len(self.buf) < n and not self.eof:
            self._block()
        return len(self.buf) >= n

    def take(self, n):
        if not self.need(n):
            return None
        out = bytes(self.buf[:n])
        del self.buf[:n]
        return out


def _u32(b, off=0):
    return struct.unpack_from("<I", b, off)[0]


def _i32(b, off=0):
    return struct.unpack_from("<i", b, off)[0]


def iter_bam(path):
    """逐条产出 dict(qname, flag, chrom, pos0, mapq, cigar, seq, qual)。"""
    with open(path, "rb") as fh:
        r = _BgzfReader(fh)
        magic = r.take(4)
        if magic != b"BAM\x01":
            raise ValueError(f"不是 BAM 文件: {path}")
        head = r.take(4)
        if head is None:
            raise ValueError(f"BAM 文件不完整（缺少头信息）: {path}")
        l_text = _i32(head)
        r.take(l_text)
        nb = r.take(4)
        if nb is None:
            raise ValueError(f"BAM 文件不完整（缺少参考列表）: {path}")
        n_ref = _i32(nb)
        refs = []
        for _ in range(n_ref):
            l_name = _i32(r.take(4))
            name_bytes = r.take(l_name) or b""
            nm = name_bytes[:-1].decode("ascii", "replace")
            r.take(4)  # l_ref
            refs.append(nm)

        while True:
            head = r.take(4)
            if head is None:
                break
            block_size = _i32(head)
            data = r.take(block_size)
            if data is None:
                break
            (
                ref_id,
                pos0,
                l_read_name,
                mapq,
                _bin,
                n_cigar,
                flag,
                l_seq,
                _nref,
                _npos,
                _tlen,
            ) = struct.unpack_from("<iiBBHHHiiii", data, 0)

            off = 32
            qname = data[off:off + l_read_name - 1].decode("ascii", "replace")
            off += l_read_name

            cigar = []
            for i in range(n_cigar):
                v = _u32(data, off + 4 * i)
                cigar.append((v >> 4, "MIDNSHP=X"[v & 0xF]))
            off += 4 * n_cigar

            seq = []
            nbytes = (l_seq + 1) // 2
            for i in range(l_seq):
                byte = data[off + i // 2]
                code = (byte >> 4) if i % 2 == 0 else (byte & 0xF)
                seq.append(BAM_SEQ[code])
            off += nbytes

            qual_bytes = data[off:off + l_seq]
            if qual_bytes and qual_bytes[0] == 0xFF:
                qual = None
            else:
                qual = qual_bytes.decode("latin-1")

            yield Alignment(
                qname=qname,
                flag=flag,
                chrom=refs[ref_id] if 0 <= ref_id < len(refs) else "*",
                pos0=pos0,
                mapq=mapq,
                cigar=cigar,
                seq="".join(seq),
                qual=qual,
            )


def iter_sam(path):
    with open_text(path) as fh:
        for line in fh:
            if not line or line[0] == "@":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            cigar = []
            if f[5] != "*":
                cigar = [(int(n), op) for n, op in CIGAR_RE.findall(f[5])]
            qual = None if f[10] == "*" else f[10]
            yield Alignment(
                qname=f[0],
                flag=int(f[1]),
                chrom=f[2],
                pos0=int(f[3]) - 1,
                mapq=int(f[4]),
                cigar=cigar,
                seq=f[9].upper(),
                qual=qual,
            )


def iter_alignments(path):
    low = path.lower()
    if low.endswith((".bam", ".bam.gz")):
        yield from iter_bam(path)
        return
    if low.endswith((".sam", ".sam.gz")):
        yield from iter_sam(path)
        return
    # 按 magic 猜
    with open(path, "rb") as fh:
        magic = fh.read(4)
    if magic == b"BAM\x01":
        yield from iter_bam(path)
    else:
        yield from iter_sam(path)


# --------------------------------------------------------------------------
# FASTQ 质控
# --------------------------------------------------------------------------


def qc_fastq(in_path, out_path, min_len, min_meanq, max_n_frac=0.1) -> dict[str, Any]:
    """读段级质控，写过滤后的 fastq.gz，返回统计 dict。"""
    total = kept = 0
    len_all, len_kept, q_all, q_kept = [], [], [], []
    tot_bases = 0

    with open_text(in_path) as fh, gzip.open(out_path, "wt", encoding="utf-8") as out:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().rstrip("\n")
            plus = fh.readline()
            qual = fh.readline().rstrip("\n")
            if not qual or len(qual) != len(seq):
                continue
            total += 1
            tot_bases += len(seq)
            len_all.append(len(seq))
            qvals = [ord(c) - 33 for c in qual]
            meanq = sum(qvals) / len(qvals) if qvals else 0
            q_all.append(meanq)

            ok = True
            if len(seq) < min_len:
                ok = False
            elif meanq < min_meanq:
                ok = False
            elif seq.count("N") / len(seq) > max_n_frac:
                ok = False

            if ok:
                kept += 1
                len_kept.append(len(seq))
                q_kept.append(meanq)
                out.write(h)
                out.write(seq + "\n")
                out.write(plus)
                out.write(qual + "\n")

            if len(len_all) and len(len_all) % 50000 == 0:
                log(f"[qc] 已处理 {len(len_all):,} 条 reads ...")

    return {
        "total": total,
        "kept": kept,
        "bases": tot_bases,
        "len_all": len_all,
        "len_kept": len_kept,
        "meanq_all": q_all,
        "meanq_kept": q_kept,
    }


# --------------------------------------------------------------------------
# 比对（外部工具）
# --------------------------------------------------------------------------

PLATFORM_PRESET = {
    "ont": "map-ont",
    "pb": "map-pb",
    "hifi": "map-hifi",
    "illumina": "sr",
}


def run_alignment(fq, fq2, ref, outdir, sample, platform, threads, index=False,
                  index_dir=None):
    """FASTQ -> 比对文件。短读优先 bowtie2（流程文件的做法），长读优先 minimap2。

    index_dir 让批量样本共用同一份 bowtie2 索引，避免每个样本重复建。
    """
    mm2, bt2, btb, samtools = (
        which("minimap2"),
        which("bowtie2"),
        which("bowtie2-build"),
        which("samtools"),
    )
    sam = os.path.join(outdir, f"{sample}.sam")
    bam = os.path.join(outdir, f"{sample}.bam")
    done = False

    use_minimap2 = mm2 and not fq2 and platform != "illumina"

    if use_minimap2:
        preset = PLATFORM_PRESET.get(platform, "map-ont")
        cmd: list[str] = [str(mm2), "-ax", str(preset), "--secondary=no",
                          "-t", str(threads), str(ref), str(fq)]
        log(f"[map] {' '.join(cmd)}")
        with open(sam, "wb") as fh:
            rc = subprocess.run(cmd, stdout=fh).returncode
        if rc != 0:
            raise SystemExit("[x] minimap2 失败")
        done = True

    elif bt2:
        # 扩增子读段两端常带引物 / Nextera 接头：bowtie2 默认 end-to-end 模式会要求
        # 整条读段都参与比对，带接头的读段几乎全部被判定为未比对（实测 0.6%）。
        # --local 允许软裁剪两端，只把插入片段比到参考上。
        if isinstance(ref, (list, tuple)):
            ref = str(ref[0])
        if btb:
            prefix = os.path.join(index_dir or outdir, "refidx")
            if not (os.path.exists(prefix + ".1.bt2") or os.path.exists(prefix + ".1.bt2l")):
                log("[map] bowtie2-build --offrate 0 建索引 ...")
                subprocess.run([btb, "--offrate", "0", ref, prefix], check=True)
        else:
            prefix = os.path.splitext(ref)[0]
            if not (os.path.exists(prefix + ".1.bt2") or os.path.exists(prefix + ".1.bt2l")):
                raise SystemExit(
                    f"[x] 找不到 bowtie2 索引（{prefix}.1.bt2），也没有 bowtie2-build。\n"
                    "    请先执行：bowtie2-build --offrate 0 ref.fa ref"
                )
        cmd: list[str] = [str(bt2), "-x", str(prefix), "-S", str(sam),
                          "--local", "--very-sensitive", "-N", "1", "-p", str(threads)]
        cmd += ["-1", str(fq), "-2", str(fq2)] if fq2 else ["-U", str(fq)]
        log(f"[map] {' '.join(cmd)}")
        subprocess.run(cmd, check=True)
        done = True

    if not done:
        if fq2:
            raise SystemExit(
                "[x] 双端（--fq2）需要 bowtie2，本机未找到。\n"
                "    请先自行比对，再用 --aln sample.bam 运行本脚本。"
            )
        raise SystemExit(
            "[x] 未找到 minimap2 / bowtie2，无法从 FASTQ 直接比对。\n"
            "    请先在服务器上比对，再用 --aln sample.bam 运行本脚本。"
        )

    if samtools and os.path.exists(sam):
        log("[map] samtools sort -> bam")
        if subprocess.run([samtools, "sort", "-@", str(threads), "-o", bam, sam]).returncode == 0:
            os.remove(sam)
            if index:
                r = subprocess.run([samtools, "index", bam], capture_output=True, text=True)
                if r.returncode == 0:
                    log(f"[map] samtools index -> {bam}.bai")
                else:
                    log(f"[!] 建索引失败：{r.stderr.strip()[:200]}")
            return bam
    elif index:
        log("[!] 没有 samtools，跳过排序与建索引（仍可直接分析）")
    return sam


# --------------------------------------------------------------------------
# 过滤与 pileup
# --------------------------------------------------------------------------


def read_length(rec):
    return sum(n for n, op in rec.cigar if op in "MIS=X")


def soft_clip_len(rec):
    return sum(n for n, op in rec.cigar if op == "S")


def aln_len(rec):
    return sum(n for n, op in rec.cigar if op in "M=X")


def in_window(chrom, pos1, windows):
    spans = windows.get(chrom)
    if not spans:
        return False
    if len(spans) == 1:
        a, b = spans[0]
        return a <= pos1 <= b
    # 区间已按起点排序：二分找到最后一个 start <= pos1 的区间
    i = bisect.bisect_right(spans, (pos1, float("inf"))) - 1
    return i >= 0 and pos1 <= spans[i][1]


def best_overlap(rec, windows, lens):
    """读段比对区与各目标区间的最大重叠。返回 (重叠碱基数, 该区间长度)。"""
    chrom = rec.chrom
    spans = windows.get(chrom)
    lengths = lens.get(chrom)
    if not spans or not lengths:
        return 0, 0
    ref_span = sum(n for n, op in rec.cigar if op in "M=XDN")
    start = rec.pos0 + 1
    end = rec.pos0 + ref_span
    best, best_len = 0, 0
    for (a, b), L in zip(spans, lengths):
        ov = max(0, min(end, b) - max(start, a) + 1)
        if ov > best:
            best, best_len = ov, L
    return best, best_len


def per_contig_min_len(opts, amp_len):
    """未显式给 --min-len 时，按该 contig（= 一条扩增子）长度自适应。"""
    if opts.min_len is not None:
        return opts.min_len
    return min(500, max(50, amp_len // 2))


def passes_filters(rec, opts, windows, lens):
    """返回 (是否通过, 失败原因)。"""
    flag = rec.flag
    if flag & opts.drop_flag:
        return False, "flag"
    if rec.chrom == "*" or not rec.cigar:
        return False, "unmapped"
    lengths = lens.get(rec.chrom)
    if not lengths:
        return False, "not_in_ref"

    rl = read_length(rec)
    if rl < per_contig_min_len(opts, int(min(lengths))):
        return False, "short"
    if rec.mapq < opts.min_mapq:
        return False, "low_mapq"
    al = aln_len(rec)
    if opts.min_aln_frac > 0 and rl and al / rl < opts.min_aln_frac:
        return False, "low_aln_frac"
    if opts.max_softclip_frac < 1.0 and rl and soft_clip_len(rec) / rl > opts.max_softclip_frac:
        return False, "high_softclip"
    if opts.min_amplicon_cov > 0:
        best_ov, span_len = best_overlap(rec, windows, lens)
        if not span_len or best_ov / span_len < opts.min_amplicon_cov:
            return False, "off_target"
    return True, ""


def build_pileup(path, seqs, opts, windows, lens):
    """遍历比对结果，逐位点计数并为 indel 事件计支持 reads 数。"""
    cov: dict[tuple[str, int], list[int]] = {}   # (chrom, pos1) -> [A, C, G, T, N]
    del_cov: dict[tuple[str, int], int] = {}     # 该位点被缺失的 reads 数
    ins_ev = Counter()   # (chrom, anchor_pos1, seq) -> reads
    del_ev = Counter()   # (chrom, anchor_pos1, length) -> reads
    del_seq = {}   # (chrom, anchor_pos1, length) -> 缺失序列

    stats = Counter()
    filt = Counter()
    chrom_valid = Counter()
    mate_cache: dict[str, tuple[str, dict[int, tuple[int, int]], set[int]]] = {}
    mate_order: deque[tuple[int, str]] = deque()
    lens_all: list[int] = []
    lens_valid: list[int] = []
    quals_valid: list[float] = []
    on_target = 0
    aln_bases = 0
    min_bq = opts.min_bq
    unknown_chrom = Counter()

    for rec in iter_alignments(path):
        stats["total"] += 1
        flag = rec.flag
        if flag & 0x4:
            continue
        stats["mapped"] += 1
        if rec.cigar:
            lens_all.append(read_length(rec))
        if flag & (0x100 | 0x800):
            continue
        stats["primary"] += 1

        lengths = lens.get(rec.chrom)
        if lengths:
            if best_overlap(rec, windows, lens)[0] > 0:
                on_target += 1
        elif rec.chrom != "*":
            unknown_chrom[rec.chrom] += 1

        ok, why = passes_filters(rec, opts, windows, lens)
        if not ok:
            filt[why] += 1
            continue

        stats["valid"] += 1
        chrom_valid[rec.chrom] += 1
        lens_valid.append(read_length(rec))
        aln_bases += aln_len(rec)
        if rec.qual:
            q = str(rec.qual)
            quals_valid.append(sum(ord(c) - 33 for c in q) / len(q))

        chrom = rec.chrom
        seq = rec.seq
        qual = rec.qual
        ref_end = rec.pos0 + sum(n for n, op in rec.cigar if op in "M=XDN")

        # ---- 双端重叠去重：同一 qname 的两条 mate 的重叠区只算一次 ----
        prev_map: Optional[dict[int, tuple[int, int]]] = None
        prev_indels: Optional[set[int]] = None
        store_map: Optional[dict[int, tuple[int, int]]] = None
        store_indels: Optional[set[int]] = None
        if opts.overlap and rec.qname:
            while mate_order and mate_order[0][0] < rec.pos0:
                _, qn = mate_order.popleft()
                mate_cache.pop(qn, None)
            prev = mate_cache.pop(rec.qname, None)
            if prev is not None and prev[0] == chrom:
                prev_map, prev_indels = prev[1], prev[2]
            elif len(mate_cache) > 200000:   # 乱序/单端数据兜底，避免吃满内存
                mate_cache.clear()
                mate_order.clear()
            if prev_map is None:
                store_map = {}
                store_indels = set()

        # ---- indel 附近屏蔽（BAQ 的廉价替代）----
        masked = None
        if opts.mask_near_indel > 0:
            masked = set()
            rp = rec.pos0
            pad = opts.mask_near_indel
            for length, op in rec.cigar:
                if op in "M=X":
                    rp += length
                elif op == "I":
                    masked.update(range(rp - pad, rp + pad + 1))
                elif op == "D":
                    masked.update(range(rp + 1 - pad, rp + 1 + length + pad))
                    rp += length
                elif op == "N":
                    rp += length

        refpos = rec.pos0  # 0-based 下一个参考位点
        qi = 0
        for length, op in rec.cigar:
            if op in "M=X":
                for k in range(length):
                    p1 = refpos + k + 1
                    if not in_window(chrom, p1, windows):
                        continue
                    if masked and p1 in masked:
                        stats["masked_bases"] += 1
                        continue
                    q = (ord(qual[qi + k]) - 33) if qual is not None else 40
                    if q < min_bq:
                        continue
                    bi = BIDX.get(seq[qi + k], 4)

                    if prev_map is not None:
                        old = prev_map.get(p1)
                        if old is not None:
                            # 重叠位点：只保留质量高的那条 mate 的碱基
                            b1, q1 = old
                            if q > q1:
                                arr = cov.get((chrom, p1))
                                if arr is not None and arr[b1] > 0:
                                    arr[b1] -= 1
                                    arr[bi] += 1
                            continue

                    key = (chrom, p1)
                    arr = cov.get(key)
                    if arr is None:
                        arr = cov[key] = [0, 0, 0, 0, 0]
                    arr[bi] += 1
                    if store_map is not None:
                        store_map[p1] = (bi, q)
                refpos += length
                qi += length

            elif op == "I":
                seg = seq[qi:qi + length]
                if length <= opts.max_indel_len and seg:
                    anchor = refpos  # 1-based：插入点前一个参考碱基
                    # 双端重叠区里同一条片段的插入只记一次
                    if in_window(chrom, anchor, windows) and not (
                            prev_indels and anchor in prev_indels):
                        ins_ev[(chrom, anchor, seg)] += 1
                        if store_indels is not None:
                            store_indels.add(anchor)
                qi += length

            elif op == "D":
                anchor = refpos + 1  # 1-based：第一个被缺失的位点
                if length <= opts.max_indel_len and in_window(chrom, anchor, windows) \
                        and not (prev_indels and anchor in prev_indels):
                    del_ev[(chrom, anchor, length)] += 1
                    if store_indels is not None:
                        store_indels.add(anchor)
                    if chrom in seqs:
                        del_seq[(chrom, anchor, length)] = seqs[chrom][anchor - 1:anchor - 1 + length].upper()
                    for k in range(length):
                        p1 = refpos + k + 1
                        if in_window(chrom, p1, windows):
                            del_cov[(chrom, p1)] = del_cov.get((chrom, p1), 0) + 1
                refpos += length

            elif op == "N":
                refpos += length

            elif op == "S":
                qi += length

            # H / P：不消耗任何一侧

        if store_map:
            mate_cache[rec.qname] = (chrom, store_map, store_indels or set())
            mate_order.append((ref_end, rec.qname))

    stats["aln_bases"] = aln_bases
    stats["on_target"] = on_target

    return {
        "cov": cov,
        "del_cov": del_cov,
        "ins_ev": ins_ev,
        "del_ev": del_ev,
        "del_seq": del_seq,
        "stats": stats,
        "filt": filt,
        "chrom_valid": chrom_valid,
        "unknown_chrom": unknown_chrom,
        "lens_all": lens_all,
        "lens_valid": lens_valid,
        "quals_valid": quals_valid,
    }


# --------------------------------------------------------------------------
# 变异判定
# --------------------------------------------------------------------------


def qc_funnel(stats, filt):
    """质控漏斗：(步骤, 剔除数, 剩余数)。filt 是每个 read 的首个失败原因，构成划分。"""
    rows = []
    remaining = stats["total"]
    unmapped = stats["total"] - stats["mapped"]
    rows.append(("未比对 (0x4)", unmapped, remaining - unmapped))
    remaining -= unmapped
    sec = stats["mapped"] - stats["primary"]
    rows.append(("secondary/supplementary", sec, remaining - sec))
    remaining -= sec
    for key, label in (
        ("flag", "重复/QC-fail 等其他 flag"),
        ("not_in_ref", "参考外 contig"),
        ("short", "读长过短"),
        ("low_mapq", "MAPQ 不足"),
        ("low_aln_frac", "比对占比过低"),
        ("high_softclip", "soft-clip 过多"),
        ("off_target", "未覆盖扩增子"),
    ):
        n = filt.get(key, 0)
        if n:
            rows.append((label, n, remaining - n))
            remaining -= n
    return rows


def depth_of(arr):
    return arr[0] + arr[1] + arr[2] + arr[3] + arr[4]


def diagnose(pile, opts):
    """过滤比例异常时给出可操作的提示，避免"有效 reads = 0"却不知道为什么。"""
    st, f = pile["stats"], pile["filt"]
    primary = st["primary"]
    if primary <= 0:
        return
    if f:
        top, n = f.most_common(1)[0]
        ratio = n / primary
        if ratio > 0.8:
            if top == "short":
                log(f"[!] {n}/{primary} 条 reads 因过短被滤（阈值 {opts.min_len_desc}）。"
                    "若是二代数据请加 --platform illumina，或调小 --min-len。")
            elif top == "off_target":
                log(f"[!] {n}/{primary} 条 reads 覆盖扩增子不足 {opts.min_amplicon_cov:.0%}。"
                    "若读段只覆盖扩增子一部分，可调小 --min-amplicon-cov。")
            elif top == "low_mapq":
                log(f"[!] {n}/{primary} 条 reads MAPQ < {opts.min_mapq}，"
                    "可能是重复区/多拷贝比对；确认后可调小 --min-mapq。")
            elif top == "not_in_ref":
                log(f"[!] {n}/{primary} 条 reads 比对到参考外的 contig，"
                    "请确认 --ref 与 BAM 使用的是同一套参考。")
    valid = st["valid"]
    if valid == 0:
        log("[!] 没有任何 reads 通过质控，结果为占位输出。")
    elif valid / primary < 0.2:
        log(f"[!] 有效 reads 仅占 primary 的 {pct(valid, primary):.1f}%，建议核对过滤参数。")


MAX_PANEL_POS = 5_000_000


def target_positions(order, cov, windows):
    """输出与统计使用的位点列表。

    与 mpileup -r 的区间口径一致：区间内**所有**位点都保留（含零深度），
    这样多扩增子一起跑时各样本的行能一一对应。总长过大时退化为只输出有覆盖的位点。
    """
    total = sum(b - a + 1 for spans in windows.values() for a, b in spans)
    if total <= MAX_PANEL_POS:
        return [(c, p) for c in order if c in windows
                for a, b in windows[c] for p in range(a, b + 1)]
    return sorted(cov)


def depth_stats(cov, positions):
    """positions 决定分母：零深度位点也算进去，避免平均深度虚高。"""
    depths = [depth_of(cov[k]) if k in cov else 0 for k in positions]
    if not depths:
        return {"mean": 0.0, "median": 0.0, "min": 0, "max": 0, "n": 0}
    return {
        "mean": sum(depths) / len(depths),
        "median": statistics.median(depths),
        "min": min(depths),
        "max": max(depths),
        "n": len(depths),
    }


def call_variants(pile, seqs, opts):
    cov = pile["cov"]
    variants = []  # dict 列表

    for (chrom, pos1), arr in cov.items():
        depth = depth_of(arr)
        rb = ref_base(seqs, chrom, pos1)
        if depth < 1:
            continue
        if rb not in BIDX or BIDX[rb] == 4:
            continue  # 参考为 N 的位点不做变异判定

        ref_cnt = arr[BIDX[rb]]
        if depth >= opts.min_depth:
            for bi, b in enumerate("ACGT"):
                if b == rb:
                    continue
                n = arr[bi]
                if n < opts.min_alt_reads:
                    continue
                vaf = n / depth
                if vaf < opts.min_vaf:
                    continue
                reasons = []
                if low_complexity(seqs.get(chrom), pos1):
                    reasons.append("LowComplexity")
                variants.append({
                    "chrom": chrom,
                    "pos": pos1,
                    "ref": rb,
                    "alt": b,
                    "type": "SNV",
                    "depth": depth,
                    "alt_reads": n,
                    "ref_reads": ref_cnt,
                    "vaf": vaf,
                    "indel_len": "",
                    "indel_seq": "",
                    "filter": ";".join(reasons) if reasons else "PASS",
                })

    # 缺失：分母 = 该位点碱基深度 + 在此位点缺失的 reads 数
    for (chrom, anchor, length), n in pile["del_ev"].items():
        arr = cov.get((chrom, anchor), [0, 0, 0, 0, 0])
        depth = depth_of(arr) + pile["del_cov"].get((chrom, anchor), 0)
        if depth < opts.min_depth or n < opts.min_alt_reads:
            continue
        vaf = n / depth
        if vaf < opts.min_vaf:
            continue
        reasons = []
        if low_complexity(seqs.get(chrom), anchor):
            reasons.append("LowComplexity")
        variants.append({
            "chrom": chrom,
            "pos": anchor,
            "ref": ref_base(seqs, chrom, anchor),
            "alt": f"-{length}",
            "type": "DEL",
            "depth": depth,
            "alt_reads": n,
            "ref_reads": depth - n,
            "vaf": vaf,
            "indel_len": -length,
            "indel_seq": pile["del_seq"].get((chrom, anchor, length), ""),
            "filter": ";".join(reasons) if reasons else "PASS",
        })

    # 插入
    for (chrom, anchor, seg), n in pile["ins_ev"].items():
        arr = cov.get((chrom, anchor))
        if arr is None:
            continue
        depth = depth_of(arr)
        if depth < opts.min_depth or n < opts.min_alt_reads:
            continue
        vaf = n / depth
        if vaf < opts.min_vaf:
            continue
        reasons = []
        if low_complexity(seqs.get(chrom), anchor):
            reasons.append("LowComplexity")
        variants.append({
            "chrom": chrom,
            "pos": anchor,
            "ref": ref_base(seqs, chrom, anchor),
            "alt": f"+{seg}",
            "type": "INS",
            "depth": depth,
            "alt_reads": n,
            "ref_reads": depth - n,
            "vaf": vaf,
            "indel_len": len(seg),
            "indel_seq": seg,
            "filter": ";".join(reasons) if reasons else "PASS",
        })

    variants.sort(key=lambda v: (v["chrom"], v["pos"], v["type"], str(v["alt"])))
    return variants


# --------------------------------------------------------------------------
# SVG 绘图（极简）
# --------------------------------------------------------------------------


class Svg:
    def __init__(self, width, height, title=""):
        self.w, self.h = width, height
        self.parts = []
        self.add(f'<rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff"/>')
        if title:
            self.text(width / 2, 22, title, size=15, anchor="middle", weight="bold")

    def add(self, s):
        self.parts.append(s)

    def text(self, x, y, s, size=11, anchor="start", fill=None, weight="normal", rotate=None):
        fill = fill or PALETTE["text"]
        tr = f' transform="rotate({rotate} {x:.1f} {y:.1f})"' if rotate else ""
        self.add(
            f'<text x="{x:.1f}" y="{y:.1f}" font-family="Segoe UI, Arial, sans-serif" '
            f'font-size="{size}" fill="{fill}" text-anchor="{anchor}" '
            f'font-weight="{weight}"{tr}>{html.escape(str(s))}</text>'
        )

    def rect(self, x, y, w, h, fill, stroke="none", rx=0, opacity=None):
        op = f' opacity="{opacity}"' if opacity is not None else ""
        self.add(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(0, w):.1f}" height="{max(0, h):.1f}" '
            f'fill="{fill}" stroke="{stroke}" rx="{rx}"{op}/>'
        )

    def line(self, x1, y1, x2, y2, stroke, width: float = 1, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{stroke}" stroke-width="{width}"{d}/>'
        )

    def polyline(self, pts, stroke, width=1.6, fill="none", opacity=None):
        if len(pts) < 2:
            return
        p = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        op = f' opacity="{opacity}"' if opacity is not None else ""
        self.add(
            f'<polyline points="{p}" fill="{fill}" stroke="{stroke}" '
            f'stroke-width="{width}" stroke-linejoin="round"{op}/>'
        )

    def polygon(self, pts, fill, stroke="none", opacity=None):
        if len(pts) < 3:
            return
        p = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        op = f' opacity="{opacity}"' if opacity is not None else ""
        self.add(f'<polygon points="{p}" fill="{fill}" stroke="{stroke}"{op}/>')

    def circle(self, cx, cy, r, fill, stroke="none"):
        self.add(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}" stroke="{stroke}"/>'
        )

    def legend(self, x, y, items, gap=95):
        for i, (label, color) in enumerate(items):
            cx = x + i * gap
            self.rect(cx, y - 9, 10, 10, color, rx=2)
            self.text(cx + 14, y, label, size=10)

    def render(self):
        head = (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" '
            f'viewBox="0 0 {self.w} {self.h}">'
        )
        return head + "".join(self.parts) + "</svg>"


class Axes:
    """把数据坐标映射到画布，并画坐标轴。"""

    def __init__(self, svg, box, xmin, xmax, ymin, ymax, xlabel="", ylabel="", yfmt=None):
        self.svg = svg
        self.x0, self.y0, self.x1, self.y1 = box
        self.xmin, self.xmax = float(xmin), float(xmax)
        self.ymin, self.ymax = float(ymin), float(ymax)
        if self.xmax <= self.xmin:
            self.xmax = self.xmin + 1
        if self.ymax <= self.ymin:
            self.ymax = self.ymin + 1
        self.yfmt = yfmt or (lambda v: f"{v:g}")
        if xlabel:
            svg.text((self.x0 + self.x1) / 2, self.y1 + 38, xlabel, size=10, anchor="middle")
        if ylabel:
            svg.text(self.x0 - 40, (self.y0 + self.y1) / 2, ylabel, size=10,
                     anchor="middle", rotate=-90)

    def sx(self, v):
        return self.x0 + (v - self.xmin) / (self.xmax - self.xmin) * (self.x1 - self.x0)

    def sy(self, v):
        v = max(self.ymin, min(self.ymax, v))
        return self.y1 - (v - self.ymin) / (self.ymax - self.ymin) * (self.y1 - self.y0)

    def frame(self, xticks=5, yticks=4):
        s = self.svg
        for i in range(yticks + 1):
            v = self.ymin + (self.ymax - self.ymin) * i / yticks
            y = self.sy(v)
            s.line(self.x0, y, self.x1, y, PALETTE["grid"], 1)
            s.text(self.x0 - 6, y + 3.5, self.yfmt(v), size=9, anchor="end", fill=PALETTE["axis"])
        for i in range(xticks + 1):
            v = self.xmin + (self.xmax - self.xmin) * i / xticks
            x = self.sx(v)
            s.line(x, self.y0, x, self.y1, PALETTE["grid"], 1)
            span = self.xmax - self.xmin
            lab = f"{v:,.0f}" if span >= 10 else (f"{v:,.1f}" if span >= 1 else f"{v:,.2f}")
            s.text(x, self.y1 + 14, lab, size=9, anchor="middle", fill=PALETTE["axis"])
        s.line(self.x0, self.y1, self.x1, self.y1, PALETTE["axis"], 1)
        s.line(self.x0, self.y0, self.x0, self.y1, PALETTE["axis"], 1)


def fig_readlen(all_lens, valid_lens):
    svg = Svg(900, 320)
    if not all_lens:
        svg.text(450, 160, "无数据", anchor="middle")
        return svg.render()
    lo = min(all_lens)
    hi = max(all_lens)
    if hi - lo < 5:          # 读长几乎一致时给出一点横向留白，否则刻度挤成一个点
        pad = max(1, int(round(hi * 0.02)) + 1)
        lo = max(0, lo - pad)
        hi = hi + pad
    bins = 40
    span = max(1, hi - lo)
    width = span / bins
    ca = [0] * bins
    cv = [0] * bins
    for v in all_lens:
        ca[min(bins - 1, int((v - lo) / width))] += 1
    for v in valid_lens:
        cv[min(bins - 1, int((v - lo) / width))] += 1
    ymax = nice_ceil(max(ca) * 1.1)
    ax = Axes(svg, (70, 20, 870, 250), lo, hi, 0, ymax, "读长 (bp)", "reads 数",
              yfmt=lambda val: f"{val:,.0f}")
    ax.frame(xticks=6, yticks=4)
    bw = (ax.x1 - ax.x0) / bins
    for i, c in enumerate(ca):
        x = ax.x0 + i * bw
        svg.rect(x, ax.sy(c), bw * 0.92, ax.y1 - ax.sy(c), "#cfd8dc")
    pts = [(ax.x0 + (i + 0.5) * bw, ax.sy(c)) for i, c in enumerate(cv)]
    svg.polyline(pts, "#1565c0", 1.8)
    svg.legend(80, 300, [("全部 reads", "#cfd8dc"), ("通过质控", "#1565c0")])
    return svg.render()


def shade_gaps(svg, ax, spans):
    """把目标区间之间的空隙涂灰，避免误读成"无变异/无覆盖"。"""
    for (_a1, b1), (a2, _b2) in zip(spans, spans[1:]):
        if a2 > b1 + 1:
            x1, x2 = ax.sx(b1 + 1), ax.sx(a2 - 1)
            svg.rect(x1, ax.y0, max(1.0, x2 - x1), ax.y1 - ax.y0, "#eceff1")


def fig_coverage(xs, depths, min_depth, chrom="", spans=()):
    svg = Svg(900, 320)
    if not depths or not xs:
        svg.text(450, 160, "无数据", anchor="middle")
        return svg.render()
    ymax = nice_ceil(max(depths) * 1.1)
    ax = Axes(svg, (70, 20, 870, 250), min(xs), max(xs), 0, ymax,
              f"{chrom} 上的位置" if chrom else "参考位点", "深度",
              yfmt=lambda val: f"{val:,.0f}")
    ax.frame(xticks=6, yticks=4)
    if spans:
        shade_gaps(svg, ax, spans)
    # 下采样，避免超大 SVG
    step = max(1, len(depths) // 1500)
    pts = []
    for i in range(0, len(depths), step):
        seg = depths[i:i + step]
        pts.append((ax.sx(xs[i]), ax.sy(sum(seg) / len(seg))))
    svg.polyline(pts, "#1565c0", 1.4)
    if min_depth:
        svg.line(ax.x0, ax.sy(min_depth), ax.x1, ax.sy(min_depth), "#ef6c00", 1, dash="5,4")
        svg.text(ax.x0 + 4, ax.sy(min_depth) - 5, f"min depth {min_depth}", size=9, fill="#ef6c00")
    return svg.render()


def fig_allele(cov, seqs, chrom, windows, variants=()):
    """非参考碱基频率（≈ 变异频率 / 编辑效率）沿扩增子分布。

    单碱基分辨率下画四条 A/C/G/T 曲线必然呈"梳齿"（每位点参考碱基不同），
    所以这里只画 1 − 参考碱基频率，变异表现为尖峰，噪声水平一目了然。
    """
    svg = Svg(900, 340)
    if not cov:
        svg.text(450, 170, "无数据", anchor="middle")
        return svg.render()
    spans = windows.get(chrom) or []
    if not spans:
        positions = sorted(p for c, p in cov if c == chrom)
        if not positions:
            svg.text(450, 170, "无数据", anchor="middle")
            return svg.render()
        a, b = positions[0], positions[-1]
    else:
        a, b = spans[0][0], spans[-1][1]
    n = max(1, b - a + 1)
    step = max(1, n // 1500)

    xs, ys = [], []
    for p in range(a, b + 1, step):
        depth = refc = 0
        for q in range(p, min(p + step, b + 1)):
            arr = cov.get((chrom, q))
            if not arr:
                continue
            d = depth_of(arr)
            if not d:
                continue
            depth += d
            rb = ref_base(seqs, chrom, q)
            i = BIDX.get(rb, 4)
            refc += arr[i] if i < 4 else 0
        xs.append(p)
        ys.append(1.0 - refc / depth if depth else 0.0)

    ymax = nice_ceil(max(0.05, (max(ys) if ys else 0.0) * 1.25))
    ax = Axes(svg, (70, 20, 870, 280), a, b, 0, ymax, "参考位点", "非参考频率",
              yfmt=lambda val: f"{val:.0%}")
    ax.frame(xticks=6, yticks=4)
    if spans:
        shade_gaps(svg, ax, spans)

    pts = [(ax.sx(x), ax.sy(y)) for x, y in zip(xs, ys)]
    svg.polygon([(ax.sx(xs[0]), ax.y1)] + pts + [(ax.sx(xs[-1]), ax.y1)],
                "#1565c0", opacity=0.22)
    svg.polyline(pts, "#1565c0", 1.2)

    # 变异位置标记
    for v in variants:
        if v["chrom"] != chrom:
            continue
        x = ax.sx(v["pos"])
        svg.line(x, ax.y0, x, ax.y1, "#000000", 0.6, dash="2,3")

    svg.text(80, 322, "非参考碱基频率 = 1 − 参考碱基频率", size=10)
    svg.text(880, 322, "虚线 = 检出变异位置", size=10, anchor="end", fill=PALETTE["axis"])
    return svg.render()


def fig_indel(variants):
    svg = Svg(900, 340)
    indels = [v for v in variants if v["type"] in ("INS", "DEL")]
    if not indels:
        svg.text(450, 170, "未检出 indel", anchor="middle")
        return svg.render()

    # 左：长度分布
    lens = [v["indel_len"] for v in indels]
    cnt = Counter(lens)
    ks = sorted(cnt)
    xmax = int(max(3, max(abs(k) for k in ks)))
    ax = Axes(svg, (70, 30, 330, 260), -xmax - 0.5, xmax + 0.5,
              0, nice_ceil(max(cnt.values()) * 1.2),
              "indel 长度 (−缺失 / +插入)", "事件数", yfmt=lambda val: f"{val:,.0f}")
    ax.frame(xticks=4, yticks=3)
    bw = (ax.x1 - ax.x0) / (2 * xmax + 1)
    for k in ks:
        x = ax.sx(k) - bw / 2
        color = PALETTE["ins"] if k > 0 else PALETTE["del"]
        svg.rect(x, ax.sy(cnt[k]), max(2, bw * 0.9), ax.y1 - ax.sy(cnt[k]), color)
    svg.line(ax.sx(0), ax.y0, ax.sx(0), ax.y1, PALETTE["axis"], 1, dash="3,3")

    # 右：位置 vs VAF
    ax2 = Axes(svg, (400, 30, 870, 260), min(v["pos"] for v in indels),
               max(v["pos"] for v in indels), 0,
               nice_ceil(max(0.05, max(v["vaf"] for v in indels)) * 1.2),
               "参考位点", "VAF", yfmt=lambda val: f"{val:.0%}")
    ax2.frame(xticks=5, yticks=3)
    for v in indels:
        color = PALETTE["ins"] if v["type"] == "INS" else PALETTE["del"]
        x, y = ax2.sx(v["pos"]), ax2.sy(v["vaf"])
        svg.line(x, ax2.y1, x, y, color, 1, dash="2,2")
        svg.circle(x, y, 3.2, color)
    svg.legend(410, 322, [("插入", PALETTE["ins"]), ("缺失", PALETTE["del"])])
    return svg.render()


# --------------------------------------------------------------------------
# 输出
# --------------------------------------------------------------------------


def write_outputs(outdir, sample, res, variants, seqs, positions, opts):
    prefix = os.path.join(outdir, sample)
    stats = res["stats"]
    ds = depth_stats(res["cov"], positions)

    # 每条扩增子（contig）的汇总
    grouped = {}
    for c, p in positions:
        grouped.setdefault(c, []).append(p)
    per_contig = []
    for c, ps in grouped.items():
        d = depth_stats(res["cov"], [(c, p) for p in ps])
        per_contig.append((c, len(ps), res["chrom_valid"].get(c, 0),
                           d["mean"], sum(1 for v in variants if v["chrom"] == c)))

    # ---- stats ----
    lines = []
    add = lines.append

    def kv(key, value):
        add(f"{key:<26}\t{value}")

    add("# amplicon_longread.py 汇总")
    add("")
    add("## 比对与质控")
    kv("total_reads", stats["total"])
    kv("mapped_reads", stats["mapped"])
    kv("primary_mapped_reads", stats["primary"])
    kv("valid_reads", stats["valid"])
    kv("min_read_len_used", opts.min_len_desc)
    kv("min_amplicon_cov", opts.min_amplicon_cov)
    kv("mapping_rate", f"{pct(stats['mapped'], stats['total']):.2f}%")
    kv("valid_rate_of_mapped", f"{pct(stats['valid'], stats['mapped']):.2f}%")
    kv("on_target_rate", f"{pct(stats['on_target'], stats['mapped']):.2f}%")
    kv("aligned_bases", stats["aln_bases"])
    kv("mean_read_len_all", f"{(sum(res['lens_all']) / len(res['lens_all'])):.1f}" if res["lens_all"] else 0)
    kv("mean_read_len_valid", f"{(sum(res['lens_valid']) / len(res['lens_valid'])):.1f}" if res["lens_valid"] else 0)
    kv("N50_valid", n50(res["lens_valid"]))
    if res.get("meanq_pre") is not None:
        kv("mean_baseq_before_qc", f"{res['meanq_pre']:.1f}")
        kv("mean_baseq_after_qc", f"{res['meanq_post']:.1f}")
    add("")
    add("## 质控漏斗")
    add("step\tremoved\tremaining\tpct_of_total")
    add(f"总 reads\t0\t{stats['total']}\t100.00%")
    for label, removed, remain in res.get("funnel", []):
        add(f"{label}\t{removed}\t{remain}\t{pct(remain, stats['total']):.2f}%")
    add(f"有效 reads\t-\t{stats['valid']}\t{pct(stats['valid'], stats['total']):.2f}%")
    add("")
    add("## 过滤统计")
    for k, v in sorted(res["filt"].items(), key=lambda x: -x[1]):
        kv(f"filtered_{k}", v)
    if res.get("unknown_chrom"):
        kv("notes", "部分 reads 比对到参考外的 contig: " +
           ", ".join(f"{c}({n})" for c, n in res["unknown_chrom"].most_common(5)))
    add("")
    add("## 运行参数（便于复现）")
    kv("mode", "illumina/短读" if opts.short_mode else "长读")
    kv("overlap_removal", "on" if opts.overlap else "off")
    kv("min_base_quality", opts.min_bq)
    kv("min_mapping_quality", opts.min_mapq)
    kv("min_depth", opts.min_depth)
    kv("min_alt_reads", opts.min_alt_reads)
    kv("min_vaf", opts.min_vaf)
    kv("max_indel_len", opts.max_indel_len)
    kv("drop_flag", hex(opts.drop_flag))
    kv("mask_near_indel", opts.mask_near_indel)
    if stats.get("masked_bases"):
        kv("masked_bases", stats["masked_bases"])
    if getattr(opts, "qc", None):
        kv("qc_config", opts.qc)
    kv("depth_cap", "无（等价 mpileup -d 1000000）")
    kv("depth_definition", "coverage.tsv 的 depth=A+C+G+T+N；variantFrq 分母=depth+del")
    add("")
    add("## 覆盖度")
    kv("coverage_mean", f"{ds['mean']:.1f}")
    kv("coverage_median", f"{ds['median']:.1f}")
    kv("coverage_min", ds["min"])
    kv("coverage_max", ds["max"])
    kv("positions", ds["n"])
    ok = sum(1 for p in positions
             if depth_of(res["cov"].get(p, [0, 0, 0, 0, 0])) >= opts.min_depth)
    kv("frac_pos_depth_ok", f"{pct(ok, max(1, len(positions))):.2f}%")
    add("")
    add("## 每条扩增子")
    add("contig\tlength\tvalid_reads\tmean_depth\tvariants")
    for c, L, nread, dmean, nvar in per_contig:
        add(f"{c}\t{L}\t{nread}\t{dmean:.1f}\t{nvar}")
    add("")
    add("## 变异")
    kv("variants_total", len(variants))
    kv("snv", sum(1 for v in variants if v["type"] == "SNV"))
    kv("insertions", sum(1 for v in variants if v["type"] == "INS"))
    kv("deletions", sum(1 for v in variants if v["type"] == "DEL"))

    with open(prefix + ".stats.txt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")

    # ---- coverage.tsv ----
    pos_iter = positions

    ins_at = Counter()
    for (c, p, seg), n in res["ins_ev"].items():
        ins_at[(c, p)] += n

    with open(prefix + ".coverage.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("chrom\tpos\tref\tdepth\tA\tC\tG\tT\tN\tdel\tins\n")
        for c, p in pos_iter:
            arr = res["cov"].get((c, p), [0, 0, 0, 0, 0])
            fh.write(
                f"{c}\t{p}\t{ref_base(seqs, c, p)}\t{depth_of(arr)}\t"
                f"{arr[0]}\t{arr[1]}\t{arr[2]}\t{arr[3]}\t{arr[4]}\t"
                f"{res['del_cov'].get((c, p), 0)}\t{ins_at.get((c, p), 0)}\n"
            )

    # ---- variantFrq.txt（兼容旧 awk 输出：参考碱基记 0，其余为 alt 频率）----
    # 分母取「碱基深度 + 该位点缺失 reads」，与 mpileup 第 4 列（awk 的 total）一致。
    with open(prefix + ".variantFrq.txt", "w", encoding="utf-8", newline="\n") as fh:
        for c, p in pos_iter:
            arr = res["cov"].get((c, p), [0, 0, 0, 0, 0])
            d = depth_of(arr) + res["del_cov"].get((c, p), 0)
            rb = ref_base(seqs, c, p)
            freqs = []
            for i, b in enumerate("ACGT"):
                v = 0.0 if b == rb else (arr[i] / d if d else 0.0)
                freqs.append(f"{b}:{v:.6f}")
            fh.write(f"{c}\t{p}\t{rb.lower()}\t" + "\t".join(freqs) + "\n")

    # ---- variants.tsv ----
    with open(prefix + ".variants.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("chrom\tpos\tref\talt\ttype\tdepth\talt_reads\tref_reads\tvaf\t"
                 "indel_len\tindel_seq\tfilter\n")
        for v in variants:
            fh.write(
                f"{v['chrom']}\t{v['pos']}\t{v['ref']}\t{v['alt']}\t{v['type']}\t"
                f"{v['depth']}\t{v['alt_reads']}\t{v['ref_reads']}\t{v['vaf']:.6f}\t"
                f"{v['indel_len']}\t{v['indel_seq']}\t{v['filter']}\n"
            )

    # ---- VCF ----
    write_vcf(prefix + ".variants.vcf", variants, seqs)
    return ds, per_contig


def write_vcf(path, variants, seqs):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##source=amplicon_longread.py\n")
        for chrom, s in seqs.items():
            fh.write(f"##contig=<ID={chrom},length={len(s)}>\n")
        fh.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n')
        fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n')
        fh.write('##INFO=<ID=AR,Number=1,Type=Integer,Description="Alt supporting reads">\n')
        fh.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="SNV/INS/DEL">\n')
        fh.write('##FILTER=<ID=LowComplexity,Description="Near homopolymer/low complexity">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        for v in variants:
            chrom, pos = v["chrom"], v["pos"]
            rb = v["ref"]
            seq = seqs.get(chrom, "")
            if v["type"] == "SNV":
                ref, alt = rb, v["alt"]
                vpos = pos
            elif v["type"] == "INS":
                ref, alt = rb, rb + v["indel_seq"]
                vpos = pos
            else:  # DEL：按 VCF 习惯左锚定（POS 为缺失前一个碱基）
                dlen = abs(v["indel_len"])
                if 1 < pos and pos - 1 + dlen <= len(seq):
                    vpos = pos - 1
                    anchor = seq[vpos - 1]
                    ref = anchor + seq[vpos:vpos + dlen]
                    alt = anchor
                elif len(seq) >= dlen + 1:  # 从第 1 位开始缺失，改用右锚定
                    vpos = 1
                    ref = seq[0:dlen + 1]
                    alt = seq[dlen:dlen + 1]
                else:  # 参考序列不足（BAM contig 与 FASTA 不一致），退化为长度描述
                    vpos = max(1, pos)
                    ref = rb
                    alt = f"<DEL{dlen}>"
            info = f"DP={v['depth']};AF={v['vaf']:.4f};AR={v['alt_reads']};TYPE={v['type']}"
            fh.write(f"{chrom}\t{vpos}\t.\t{ref}\t{alt}\t.\t{v['filter']}\t{info}\n")


# --------------------------------------------------------------------------
# HTML 报告
# --------------------------------------------------------------------------


def render_report(outdir, sample, res, variants, fig_paths, ds, per_contig=(), opts=None):
    stats = res["stats"]
    cards = [
        ("总 reads", f"{stats['total']:,}"),
        ("mapped", f"{stats['mapped']:,}"),
        ("有效 mapping reads", f"{stats['valid']:,}"),
        ("mapping 率", f"{pct(stats['mapped'], stats['total']):.1f}%"),
        ("有效 / mapped", f"{pct(stats['valid'], max(1, stats['mapped'])):.1f}%"),
        ("平均深度", f"{ds['mean']:.1f}×"),
        ("检出变异", f"{len(variants)}"),
        ("其中 indel", f"{sum(1 for v in variants if v['type'] != 'SNV')}"),
    ]
    card_html = "".join(
        f'<div class="card"><div class="k">{html.escape(k)}</div>'
        f'<div class="v">{html.escape(v)}</div></div>'
        for k, v in cards
    )

    rows = []
    for v in sorted(variants, key=lambda x: -x["vaf"])[:200]:
        rows.append(
            "<tr>"
            f"<td>{html.escape(v['chrom'])}</td><td>{v['pos']}</td>"
            f"<td>{html.escape(str(v['ref']))}</td><td>{html.escape(str(v['alt']))}</td>"
            f"<td>{v['type']}</td><td>{v['depth']}</td><td>{v['alt_reads']}</td>"
            f"<td>{v['vaf']:.2%}</td><td>{html.escape(v['filter'])}</td>"
            "</tr>"
        )
    if not rows:
        rows.append('<tr><td colspan="9">未检出通过的变异</td></tr>')

    figs = "".join(
        f'<section><h2>{html.escape(title)}</h2>{svg}</section>'
        for title, svg in fig_paths
    )

    if opts is not None:
        valid_note = (
            f"有效 mapping reads = 非 unmapped/secondary/supplementary/duplicate、"
            f"MAPQ ≥ {opts.min_mapq}、读长 ≥ {opts.min_len_desc}、BQ ≥ {opts.min_bq}"
            + (f"、比对区覆盖扩增子 ≥ {opts.min_amplicon_cov:.0%}。" if opts.min_amplicon_cov
               else "。")
        )
        mode_note = ("illumina 短读" if opts.short_mode else "长读") + \
                    (" · 已做双端重叠去重" if opts.overlap else " · 未做重叠去重")
    else:
        valid_note = ""
        mode_note = ""

    funnel_rows = "".join(
        f"<tr><td>{html.escape(lbl)}</td><td>{removed:,}</td><td>{remain:,}</td>"
        f"<td>{pct(remain, max(1, stats['total'])):.2f}%</td></tr>"
        for lbl, removed, remain in res.get("funnel", [])
    )
    funnel_section = f"""
  <section><h2>质控漏斗（当前参数下每一步剩余 reads）</h2>
    <table>
      <thead><tr><th>步骤</th><th>剔除</th><th>剩余</th><th>占总 reads</th></tr></thead>
      <tbody>
        <tr><td>总 reads</td><td>0</td><td>{stats['total']:,}</td><td>100.00%</td></tr>
        {funnel_rows}
        <tr><td><b>有效 reads</b></td><td>-</td><td><b>{stats['valid']:,}</b></td>
        <td><b>{pct(stats['valid'], max(1, stats['total'])):.2f}%</b></td></tr>
      </tbody>
    </table>
  </section>"""

    ct_rows = "".join(
        f"<tr><td>{html.escape(c)}</td><td>{L}</td><td>{nread:,}</td>"
        f"<td>{dmean:.1f}×</td><td>{nvar}</td></tr>"
        for c, L, nread, dmean, nvar in per_contig
    )
    contig_section = ""
    if ct_rows:
        contig_section = f"""
  <section><h2>每条扩增子汇总</h2>
    <table>
      <thead><tr><th>contig</th><th>目标 bp</th><th>有效 reads</th>
      <th>平均深度</th><th>变异数</th></tr></thead>
      <tbody>{ct_rows}</tbody>
    </table>
  </section>"""

    doc = f"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>{html.escape(sample)} — amplicon 变异报告</title>
<style>
 body {{ font-family: "Segoe UI", "Microsoft YaHei", Arial, sans-serif; margin: 0;
        background: #fafafa; color: #263238; }}
 header {{ background: #0d47a1; color: #fff; padding: 18px 28px; }}
 header h1 {{ margin: 0; font-size: 20px; font-weight: 600; }}
 header p {{ margin: 6px 0 0; font-size: 12px; opacity: .85; }}
 main {{ padding: 18px 28px 40px; max-width: 980px; margin: 0 auto; }}
 .cards {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 10px;
           margin: 14px 0 22px; }}
 .card {{ background: #fff; border: 1px solid #e0e0e0; border-radius: 8px;
          padding: 10px 12px; }}
 .card .k {{ font-size: 11px; color: #607d8b; }}
 .card .v {{ font-size: 18px; font-weight: 600; margin-top: 2px; }}
 section {{ background: #fff; border: 1px solid #e0e0e0; border-radius: 8px;
            padding: 10px 14px 6px; margin-bottom: 16px; }}
 section h2 {{ font-size: 13px; font-weight: 600; margin: 4px 0 6px; color: #455a64; }}
 svg {{ max-width: 100%; height: auto; }}
 table {{ width: 100%; border-collapse: collapse; font-size: 12px; }}
 th, td {{ border-bottom: 1px solid #eceff1; padding: 5px 6px; text-align: left; }}
 th {{ background: #eceff1; font-weight: 600; }}
 tr:hover td {{ background: #f5f9ff; }}
 .note {{ font-size: 11px; color: #78909c; margin-top: 8px; }}
</style></head><body>
<header>
  <h1>{html.escape(sample)} · amplicon 变异分析</h1>
  <p>质控过滤 · 有效 mapping 统计 · SNV/Indel 检测 · {html.escape(mode_note)}</p>
</header>
<main>
  <div class="cards">{card_html}</div>
  {funnel_section}
  {contig_section}
  {figs}
  <section><h2>变异列表（按 VAF 排序，最多 200 条）</h2>
    <table>
      <thead><tr><th>chrom</th><th>pos</th><th>ref</th><th>alt</th><th>type</th>
      <th>depth</th><th>alt_reads</th><th>VAF</th><th>filter</th></tr></thead>
      <tbody>{''.join(rows)}</tbody>
    </table>
    <p class="note">完整结果见 {html.escape(sample)}.variants.tsv / .variantFrq.txt / .variants.vcf</p>
    <p class="note">{html.escape(valid_note)}</p>
    <p class="note">{html.escape(mode_note)}</p>
  </section>
</main></body></html>
"""
    path = os.path.join(outdir, f"{sample}.report.html")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(doc)
    return path


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------


def build_parser():
    p = argparse.ArgumentParser(
        description="amplicon 变异分析：二代双端 / 三代长读，质控 + mapping 统计 + indel + 可视化",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    src = p.add_mutually_exclusive_group()
    src.add_argument("--fq", nargs="+",
                     help="原始 FASTQ（可多个/通配符/目录/列表文件），会自动比对")
    src.add_argument("--aln", "--bam", "--sam", dest="aln", nargs="+",
                     help="已比对的 BAM/SAM（可多个/通配符/目录/列表文件）")
    p.add_argument("--fq2", default=None,
                   help="双端 R2（配合 --fq；对应流程里的 -1/-2，走 bowtie2；不支持批量）")

    p.add_argument("--ref", default=None,
                   help="参考序列 FASTA（amplicon 几百 bp 到几 kb 均可）")
    p.add_argument("--region", "-r", action="append", default=None,
                   help="变异区间，可重复或逗号分隔，如 -r chr1:1-800,chr1:1000-1800")
    p.add_argument("--outdir", default=None,
                   help="输出目录（默认 result，或脚本顶部 CONFIG_OUTDIR）")
    p.add_argument("--sample", default=None,
                   help="样本名（默认取文件名；批量模式下忽略，按文件名命名）")
    p.add_argument("--platform", default=None,
                   choices=list(PLATFORM_PRESET),
                   help="测序平台：illumina 走短读默认，ont/pb/hifi 走长读默认；"
                        "不填则按读长中位数自动判断（<300 bp 视为短读）")
    p.add_argument("--threads", type=int, default=4)

    p.add_argument("--index", dest="index", action="store_true", default=None,
                   help="为 BAM 建 .bai（需 samtools）；从 FASTQ 起跑时默认开启")
    p.add_argument("--no-index", dest="index", action="store_false",
                   default=argparse.SUPPRESS, help="即使有 samtools 也不建索引")
    p.add_argument("--overlap-removal", dest="overlap", action="store_true", default=None,
                   help="双端重叠区只计一次；默认双端/illumina 开启")
    p.add_argument("--no-overlap-removal", dest="overlap", action="store_false",
                   default=argparse.SUPPRESS,
                   help="关闭重叠区去重（与 samtools mpileup -x 等价）")

    q = p.add_argument_group("质控（读段级）")
    q.add_argument("--qc", default=None, metavar="\"k=v,k=v\"",
                   help="一行配置多个质控参数，如 "
                        "\"min_len=150,mapq=20,bq=10,amp_cov=0.5\"；"
                        "可用键：min_len/len, min_mapq/mapq, min_bq/bq, min_aln_frac, "
                        "max_softclip_frac/softclip, min_amplicon_cov/amp_cov, "
                        "min_meanq, drop_flag, overlap")
    q.add_argument("--min-len", type=int, default=None,
                   help="最短读长；长读默认按 contig 自适应 min(500, max(50, 长度/2))，短读默认 50")
    q.add_argument("--min-meanq", type=float, default=None,
                   help="FASTQ 模式平均碱基质量下限；长读默认 7，短读默认 20")
    q.add_argument("--min-mapq", type=int, default=None,
                   help="比对质量下限（默认 20）")
    q.add_argument("--min-aln-frac", type=float, default=None,
                   help="比对长度/读长 下限；长读默认 0，短读默认 0.8")
    q.add_argument("--max-softclip-frac", type=float, default=None,
                   help="soft-clip 占比上限；长读默认 1.0，短读默认 0.3")
    q.add_argument("--min-amplicon-cov", type=float, default=None,
                   help="读段覆盖其扩增子区间的最小比例；长读默认 0.5，短读默认 0")
    q.add_argument("--drop-flag", type=lambda s: int(s, 0), default=None,
                   help=f"丢弃的 SAM flag（默认 {hex(DEFAULT_DROP_FLAG)}；对齐 mpileup 可用 0xf06）")
    q.add_argument("--mask-near-indel", type=int, default=None, metavar="N",
                   help="屏蔽距 indel ≤N bp 的碱基（BAQ 的廉价替代）；默认 0=关闭")

    b = p.add_argument_group("变异判定（碱基级）")
    b.add_argument("--min-bq", type=int, default=None,
                   help="碱基质量下限；长读默认 7，短读默认 13（与 mpileup 默认一致）")
    b.add_argument("--min-depth", type=int, default=10, help="最低深度")
    b.add_argument("--min-alt-reads", type=int, default=3, help="最低支持 reads 数")
    b.add_argument("--min-vaf", type=float, default=0.01, help="最低 VAF")
    b.add_argument("--max-indel-len", type=int, default=200, help="超过此长度的 indel 不记录")
    return p


def sniff_read_stats(fq=None, aln=None, n=500) -> tuple[Optional[float], Optional[float]]:
    """抽样估计 (中位数, p90) 读长，用于判断二代/三代。"""
    lens = []
    if fq:
        with open_text(fq) as fh:
            while len(lens) < n:
                h = fh.readline()
                if not h:
                    break
                s = fh.readline().strip()
                fh.readline()
                fh.readline()
                if s:
                    lens.append(len(s))
    elif aln:
        for rec in iter_alignments(aln):
            if rec.flag & 0x4 or not rec.cigar:
                continue
            lens.append(read_length(rec))
            if len(lens) >= n:
                break
    if not lens:
        return None, None
    lens.sort()
    med = lens[len(lens) // 2]
    p90 = lens[min(len(lens) - 1, int(len(lens) * 0.9))]
    return med, p90


def resolve_mode_defaults(args, path=None, kind=None):
    """按二代短读 / 三代长读填默认值，用户显式给的值不动。"""
    if argval(args, "platform") is None:
        if argval(args, "fq2"):
            args.platform = "illumina"
        else:
            med, p90 = sniff_read_stats(fq=path if kind == "fq" else None,
                                        aln=path if kind == "aln" else None)
            # 用 p90 而不是中位数：ONT 里混有短片段时中位数会偏低，p90 更稳
            args.platform = "illumina" if (p90 is not None and p90 < 400) else "ont"
            if med is not None:
                m, q90 = float(med), float(p90) if p90 is not None else 0.0
                log(f"[i] 未指定 --platform：读长中位数 {m:g} bp、p90 {q90:g} bp "
                    f"-> 判为 {args.platform}（不对请显式指定）")

    short = (args.platform == "illumina") or bool(args.fq2)
    args.short_mode = short
    if short:
        if argval(args, "min_len") is None:
            args.min_len = 50
        if argval(args, "min_bq") is None:
            args.min_bq = 13
        if argval(args, "min_aln_frac") is None:
            args.min_aln_frac = 0.8
        if argval(args, "max_softclip_frac") is None:
            args.max_softclip_frac = 0.3
        if argval(args, "min_amplicon_cov") is None:
            args.min_amplicon_cov = 0.0
        if argval(args, "min_meanq") is None:
            args.min_meanq = 20.0
    else:
        if argval(args, "min_bq") is None:
            args.min_bq = 7
        if argval(args, "min_aln_frac") is None:
            args.min_aln_frac = 0.0
        if argval(args, "max_softclip_frac") is None:
            args.max_softclip_frac = 1.0
        if argval(args, "min_amplicon_cov") is None:
            args.min_amplicon_cov = 0.5
        if argval(args, "min_meanq") is None:
            args.min_meanq = 7.0

    if argval(args, "mask_near_indel") is None:
        args.mask_near_indel = 0
    if argval(args, "min_mapq") is None:
        args.min_mapq = 20
    if argval(args, "drop_flag") is None:
        args.drop_flag = DEFAULT_DROP_FLAG
    if argval(args, "overlap") is None:
        args.overlap = short
    if argval(args, "index") is None:
        args.index = bool(args.fq) and which("samtools") is not None

    mode = "illumina/短读" if short else f"{args.platform}/长读"
    len_desc = args.min_len if args.min_len is not None else "auto/contig"
    log(f"[i] 模式 {mode}：min_len={len_desc} min_bq={args.min_bq} "
        f"aln_frac={args.min_aln_frac} softclip={args.max_softclip_frac} "
        f"amp_cov={args.min_amplicon_cov} mapq={args.min_mapq} "
        f"meanq={args.min_meanq} 重叠去重={'开' if args.overlap else '关'} "
        f"indel附近屏蔽={args.mask_near_indel}bp 建索引={'开' if args.index else '关'}")
    return args


def classify_input(path):
    low = path.lower()
    if low.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return "fq"
    if low.endswith((".bam", ".sam", ".bam.gz", ".sam.gz")):
        return "aln"
    return None


def expand_paths(items):
    """展开目录 / 通配符 / 列表文件（.txt/.list，一行一个，支持 # 注释）。"""
    out = []
    for raw in items:
        for it in (raw if isinstance(raw, (list, tuple)) else [raw]):
            it = os.path.expandvars(os.path.expanduser(str(it).strip()))
            if not it:
                continue
            if os.path.isdir(it):
                for fn in sorted(os.listdir(it)):
                    if classify_input(fn):
                        out.append(os.path.join(it, fn))
            elif any(ch in it for ch in "*?["):
                out.extend(sorted(glob.glob(it)))
            elif it.lower().endswith((".txt", ".list", ".tsv")) and os.path.exists(it):
                with open(it, encoding="utf-8-sig") as fh:
                    for line in fh:
                        line = line.strip()
                        if line and not line.startswith("#"):
                            out.extend(expand_paths([line]))
            else:
                out.append(it)
    seen, uniq = set(), []
    for p in out:
        ap = os.path.abspath(p)
        if ap not in seen:
            seen.add(ap)
            uniq.append(p)
    return uniq


def sample_name(path, explicit=None) -> str:
    if explicit:
        return str(explicit)
    name = os.path.basename(str(path))
    for suf in (".gz", ".fastq", ".fq", ".bam", ".sam"):
        if name.lower().endswith(suf):
            name = name[: -len(suf)]
    return name or "sample"


def run_one(path, kind, base_args, ctx, sample, outdir):
    """处理一个样本，返回汇总 dict。"""
    args = copy.copy(base_args)
    args = resolve_mode_defaults(args, path, kind)
    os.makedirs(outdir, exist_ok=True)
    order, seqs = ctx["order"], ctx["seqs"]
    windows, lens = ctx["windows"], ctx["lens"]

    lens_flat = [L for v in lens.values() for L in v]
    if argval(args, "min_len") is None:
        lo = min(min(500, max(50, L // 2)) for L in lens_flat)
        hi = max(min(500, max(50, L // 2)) for L in lens_flat)
        args.min_len_desc = f"auto/contig {lo}~{hi}"
        log(f"[i] 读长下限按 contig 自适应：{lo}~{hi} bp（扩增子 {min(lens_flat)}~{max(lens_flat)} bp）")
    else:
        args.min_len_desc = str(args.min_len)

    res: dict[str, Any] = {"meanq_pre": None}
    aln_path = path
    if kind == "fq":
        qc_path = os.path.join(outdir, f"{sample}.qc.fastq.gz")
        log(f"[qc] 过滤 FASTQ -> {qc_path}")
        qc_min_len = args.min_len if args.min_len is not None else \
            min(min(500, max(50, L // 2)) for L in lens_flat)
        qc = qc_fastq(path, qc_path, qc_min_len, args.min_meanq)
        q_all = qc["meanq_all"] or []
        res["meanq_pre"] = (sum(q_all) / len(q_all)) if q_all else None
        log(f"[qc] {int(qc['total']):,} -> {int(qc['kept']):,} 条通过"
            f"（读长下限 {qc_min_len} bp）")

        qc2_path = None
        if argval(args, "fq2"):
            qc2_path = os.path.join(outdir, f"{sample}.qc.R2.fastq.gz")
            qc2 = qc_fastq(args.fq2, qc2_path, qc_min_len, args.min_meanq)
            log(f"[qc] R2 {int(qc2['total']):,} -> {int(qc2['kept']):,} 条通过")
        aln_path = run_alignment(qc_path, qc2_path, args.ref, outdir, sample,
                                 args.platform, args.threads, args.index,
                                 ctx.get("shared_dir"))
    elif args.index:
        samtools = which("samtools")
        if not samtools:
            log("[!] 未找到 samtools，跳过对输入 BAM 建索引")
        elif aln_path.lower().endswith(".bam"):
            r = subprocess.run([samtools, "index", aln_path], capture_output=True, text=True)
            if r.returncode == 0:
                log(f"[i] 索引已生成 {aln_path}.bai")
            else:
                log("[!] 建索引失败，BAM 可能未按坐标排序")

    log(f"[i] 读取比对结果 {aln_path}")
    pile = build_pileup(aln_path, seqs, args, windows, lens)
    res.update(pile)
    pile_quals = cast(list[float], pile["quals_valid"])
    res["meanq_post"] = (sum(pile_quals) / len(pile_quals)) if pile_quals else 0.0
    pile_stats = cast(dict[str, int], pile["stats"])

    if pile_stats["total"] == 0:
        log("[!] 比对结果里没有记录，请检查文件是否为空")
    diagnose(pile, args)

    variants = call_variants(pile, seqs, args)
    res["funnel"] = qc_funnel(res["stats"], res["filt"])
    log(f"[i] 有效 reads {pile_stats['valid']:,}，检出变异 {len(variants):,}")

    positions = target_positions(order, res["cov"], windows)
    ds, per_contig = write_outputs(outdir, sample, res, variants, seqs, positions, args)

    tally = Counter(c for c, _ in res["cov"])
    chrom = max(windows, key=lambda c: tally.get(c, 0)) if windows else (order[0] if order else "chr")
    xs = [k[1] for k in positions if k[0] == chrom]
    depths = [depth_of(res["cov"][k]) if k in res["cov"] else 0
              for k in positions if k[0] == chrom]
    spans = windows.get(chrom, [])
    if len(windows) > 1:
        log(f"[i] 图仅展示 reads 最多的 contig：{chrom}（其余见 coverage.tsv）")

    figs = [
        ("读长分布（全部 vs 有效）", fig_readlen(res["lens_all"], res["lens_valid"])),
        (f"覆盖深度（{chrom}）", fig_coverage(xs, depths, args.min_depth, chrom, spans)),
        (f"非参考碱基频率（{chrom}）", fig_allele(res["cov"], seqs, chrom, windows, variants)),
        ("Indel 图谱", fig_indel(variants)),
    ]
    for name, (_title, svg) in zip(["readlen", "coverage", "allele", "indel"], figs):
        with open(os.path.join(outdir, f"{sample}.{name}.svg"), "w",
                  encoding="utf-8", newline="\n") as fh:
            fh.write(svg)

    report = render_report(outdir, sample, res, variants, figs, ds, per_contig, args)

    st = res["stats"]
    return {
        "sample": sample,
        "input": path,
        "outdir": outdir,
        "total": st["total"],
        "mapped": st["mapped"],
        "valid": st["valid"],
        "valid_pct": pct(st["valid"], st["total"]),
        "depth": ds["mean"],
        "snv": sum(1 for v in variants if v["type"] == "SNV"),
        "ins": sum(1 for v in variants if v["type"] == "INS"),
        "del": sum(1 for v in variants if v["type"] == "DEL"),
        "report": report,
        "funnel": res["funnel"],
        "mode": "illumina/短读" if args.short_mode else f"{args.platform}/长读",
    }


def print_sample_summary(r):
    print()
    print("=" * 56)
    print(f" 样本            : {r['sample']}  ({r.get('mode','')})")
    print(f" 总 reads        : {r['total']:,}")
    print(f" mapped reads    : {r['mapped']:,}  ({pct(r['mapped'], max(1, r['total'])):.1f}%)")
    print(f" 有效 mapped     : {r['valid']:,}  ({pct(r['valid'], max(1, r['mapped'])):.1f}% of mapped)")
    for label, removed, remain in r.get("funnel") or []:
        if removed:
            print(f"   - {label:<24} -{removed:,} -> {remain:,}")
    print(f"   有效 reads 占比 : {r['valid_pct']:.1f}% of total")
    print(f" 平均深度        : {r['depth']:.1f}x")
    print(f" 变异 (SNV/INS/DEL): {r['snv']} / {r['ins']} / {r['del']}")
    print(f" 报告            : {r['report']}")
    print("=" * 56)


def write_batch_summary(outdir, rows):
    path = os.path.join(outdir, "summary.tsv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample\ttotal_reads\tmapped\tvalid\tvalid_pct\tmean_depth\t"
                 "snv\tins\tdel\tmode\treport\n")
        for r in rows:
            fh.write(f"{r['sample']}\t{r['total']}\t{r['mapped']}\t{r['valid']}\t"
                     f"{r['valid_pct']:.2f}\t{r['depth']:.1f}\t{r['snv']}\t"
                     f"{r['ins']}\t{r['del']}\t{r.get('mode','')}\t{r['report']}\n")
    return path


def resolve_inputs(args):
    """合并配置区 / 命令行，得到 [(path, kind)]。"""
    ref = args.ref or CONFIG_REF or None
    if not ref:
        raise SystemExit("[x] 缺少参考序列：用 --ref，或填脚本顶部 CONFIG_REF")
    # CONFIG_REF 允许写成列表（与 CONFIG_INPUTS 一致），下游 subprocess / os.path 需要字符串
    if isinstance(ref, (list, tuple)):
        ref = ref[0]

    if args.region is None:
        args.region = CONFIG_REGIONS or None
    if argval(args, "qc") is None and CONFIG_QC:
        args.qc = CONFIG_QC
    if argval(args, "platform") is None and CONFIG_PLATFORM:
        args.platform = CONFIG_PLATFORM
    if not args.outdir:
        args.outdir = CONFIG_OUTDIR or "result"
    if not args.fq and not args.aln and CONFIG_INPUTS:
        args.aln = CONFIG_INPUTS

    if not args.fq and not args.aln:
        raise SystemExit("[x] 没有输入文件：用 --fq/--aln，或填脚本顶部 CONFIG_INPUTS")

    src = args.fq if args.fq else args.aln
    kind_hint = "fq" if args.fq else "aln"
    paths = expand_paths([src] if isinstance(src, str) else src)
    if not paths:
        raise SystemExit(f"[x] 没有匹配到任何文件：{src}")
    items = []
    for p in paths:
        kind = classify_input(p)
        if kind is None:
            kind = kind_hint
        items.append((p, kind))
    for p, _ in items:
        if not os.path.exists(p):
            raise SystemExit(f"[x] 文件不存在：{p}")
    return ref, items


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.fq2 and not args.fq:
        raise SystemExit("[x] --fq2 只能和 --fq 一起用（双端）")
    if argval(args, "fq2"):
        args.fq2 = os.path.expandvars(os.path.expanduser(args.fq2))
        if not os.path.exists(args.fq2):
            raise SystemExit(f"[x] 找不到双端 R2 文件：{args.fq2}")

    ref, items = resolve_inputs(args)
    if args.fq2 and len(items) > 1:
        raise SystemExit("[x] 批量模式不支持 --fq2（R1/R2 请先合并成单文件或分开跑）")

    os.makedirs(args.outdir, exist_ok=True)
    if args.qc:
        args = apply_qc_spec(args, args.qc)
    args.ref = ref

    order, seqs = load_reference(ref)
    regions = parse_regions(args.region)
    windows = build_windows(regions, seqs, order)
    lens = window_lens(windows)
    if regions:
        total_bp = sum(b - a + 1 for spans in windows.values() for a, b in spans)
        n_spans = sum(len(sp) for sp in windows.values())
        log(f"[i] 目标区间 {n_spans} 个，共 {total_bp:,} bp："
            + "; ".join(f"{c}:{a}-{b}" for c, sp in windows.items() for a, b in sp))
    else:
        log(f"[i] 未指定 --region，按整个参考分析（{len(seqs)} 条 contig）")

    ctx = {"order": order, "seqs": seqs, "windows": windows, "lens": lens,
           "shared_dir": args.outdir}
    total = len(items)
    used = set()
    rows = []
    for i, (path, kind) in enumerate(items, 1):
        sample = sample_name(path, args.sample if total == 1 else None)
        base = sample
        n = 2
        while sample in used:
            sample = f"{base}_{n}"
            n += 1
        used.add(sample)
        outdir = args.outdir if total == 1 else os.path.join(str(args.outdir), sample)
        log(f"[i] === [{i}/{total}] {sample} ({kind}) -> {outdir}")
        try:
            r = run_one(path, kind, args, ctx, sample, outdir)
        except Exception as exc:                      # 单个样本失败不影响整批
            if total == 1:
                raise
            log(f"[!] {sample} 处理失败：{type(exc).__name__}: {exc}")
            rows.append({"sample": sample, "input": path, "outdir": outdir,
                         "total": 0, "mapped": 0, "valid": 0, "valid_pct": 0.0,
                         "depth": 0.0, "snv": 0, "ins": 0, "del": 0,
                         "report": "", "funnel": [], "mode": ""})
            continue
        rows.append(r)
        if total == 1:
            print_sample_summary(r)
        else:
            nv = int(r["valid"])
            nt = int(r["total"])
            log(f"[i] [{i}/{total}] {sample}: 有效 {nv:,} / {nt:,} "
                f"({float(r['valid_pct']):.1f}%)，变异 "
                f"{int(r['snv']) + int(r['ins']) + int(r['del'])}")

    if len(rows) > 1:
        summ = write_batch_summary(args.outdir, rows)
        print()
        print(f"{'sample':<20}{'reads':>10}{'valid':>10}{'valid%':>9}"
              f"{'depth':>9}{'SNV':>6}{'INS':>5}{'DEL':>5}")
        for r in rows:
            print(f"{r['sample']:<20}{r['total']:>10,}{r['valid']:>10,}"
                  f"{r['valid_pct']:>8.1f}%{r['depth']:>9.1f}"
                  f"{r['snv']:>6}{r['ins']:>5}{r['del']:>5}")
        print(f"\n汇总表：{summ}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
