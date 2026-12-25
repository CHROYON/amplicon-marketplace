#!/usr/bin/env python3
"""发布前隐私自检：阻断数据文件、本机私有路径与项目敏感标识进入公开仓库/skill。

设计约束（重要）：
- 本脚本只包含通用结构规则，不含任何真实项目编号、样本名、参考序列名、
  真实计数/占比、真实多位点组合、机构/人员名或本机私有路径字面量；
- 项目特定的敏感签名放在本地规则文件（默认 .privacy_signatures.json，已 gitignore），
  支持 SHA-256 哈希签名与自定义正则，不随发布包分发；
- 用 ``--hash <文本>`` 生成单条签名，用 ``--sign-from <明文清单>`` 批量生成规则文件，
  明文清单留在仓库外即可；
- 命中任一规则即以退出码 1 结束，防止带真实数据的版本被提交或打包。

用法：
  python tools/privacy_check.py [目录] [--rules 规则文件]
  python tools/privacy_check.py --hash "敏感标识"
  python tools/privacy_check.py --sign-from 本地明文清单.txt [--rules 输出文件]
"""
import argparse
import hashlib
import json
import os
import re
import sys

# 不允许随发布包分发的测序数据 / 分析结果文件后缀
BAD_EXT = (
    ".fastq", ".fq", ".gz", ".sam", ".bam", ".cram", ".bai", ".ab1", ".vcf",
    ".variantfrq.txt", ".coverage.tsv", ".focus.tsv", ".fasta", ".fa",
    ".fna", ".tsv",
)
SKIP_DIRS = {".git", "__pycache__", ".venv", "node_modules"}
TEXT_EXT = (
    ".py", ".md", ".json", ".txt", ".html", ".svg", ".toml",
    ".yaml", ".yml", ".js", ".css",
)
DEFAULT_RULES = ".privacy_signatures.json"

# 通用结构特征：只描述形态，不含任何真实标识
GENERIC_PATTERNS = [
    ("疑似本机绝对路径", re.compile(r"[A-Za-z]:[\\/](?:[^\\\s/:*?\"<>|]+[\\/])+")),
    ("疑似用户主目录路径", re.compile(r"/(?:Users|home|Volumes)/[A-Za-z0-9_.-]+/")),
    ("疑似样本编号目录", re.compile(r"\b\d{2}-\d{8,12}\b")),
]

# 允许的通用占位根目录（带这些前缀的 Windows 路径视为无参运行示例）
ALLOW_PATH = re.compile(
    r"^[A-Za-z]:[\\/](?:data|rawdata|tmp|temp|out|results|demo|example)[\\/]",
    re.IGNORECASE,
)

# 用于匹配哈希签名的候选连续片段（含常见分隔符与中日韩文字）
CANDIDATE_TOKEN = re.compile(r"[A-Za-z0-9_.\-+/,:\\@\u4e00-\u9fff]+")


def digest(text):
    """对规范化后的文本生成 SHA-256 签名（小写、去首尾空白）。"""
    norm = text.strip().lower()
    return hashlib.sha256(norm.encode("utf-8")).hexdigest()


def load_rules(path):
    """读取本地规则文件；不存在时返回空规则。"""
    rules = {"hashes": set(), "patterns": []}
    if not path or not os.path.isfile(path):
        return rules
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    for h in data.get("hashes", []):
        if isinstance(h, str) and h.strip():
            rules["hashes"].add(h.strip().lower())
    for pat in data.get("patterns", []):
        if isinstance(pat, str) and pat.strip():
            rules["patterns"].append(re.compile(pat))
    return rules


def write_signatures(plaintext_file, out_file):
    """从仓库外的明文清单生成仅含哈希签名的本地规则文件。"""
    with open(plaintext_file, encoding="utf-8") as fh:
        items = [line.strip() for line in fh if line.strip() and not line.lstrip().startswith("#")]
    data = {"hashes": sorted({digest(x) for x in items}), "patterns": []}
    with open(out_file, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=2)
        fh.write("\n")
    return len(data["hashes"])


def line_hits(line, rules):
    """返回该行命中的原因列表。"""
    reasons = []

    for name, pat in GENERIC_PATTERNS:
        for m in pat.finditer(line):
            if name == "疑似本机绝对路径" and ALLOW_PATH.match(m.group(0)):
                continue
            reasons.append(name)
            break

    for pat in rules["patterns"]:
        if pat.search(line):
            reasons.append("本地自定义规则")
            break

    if rules["hashes"]:
        low = line.lower()
        tokens = [m.group(0).strip(" \t,;:!?()[]\"'") for m in CANDIDATE_TOKEN.finditer(low)]
        tokens = [t for t in tokens if t]
        candidates = set(tokens)
        for i in range(len(tokens) - 1):
            candidates.add(tokens[i] + " " + tokens[i + 1])
        if any(digest(c) in rules["hashes"] for c in candidates):
            reasons.append("本地哈希签名")

    return reasons


def check(root, rules):
    hits = []
    for dp, dns, fs in os.walk(root):
        dns[:] = [d for d in dns if d not in SKIP_DIRS]
        for f in fs:
            p = os.path.join(dp, f)
            rel = os.path.relpath(p, root)
            if f.lower().endswith(BAD_EXT):
                hits.append((rel, 0, "数据文件禁止随发布包分发"))
                continue
            if not f.endswith(TEXT_EXT):
                continue
            with open(p, encoding="utf-8", errors="ignore") as fh:
                for i, line in enumerate(fh, 1):
                    for reason in line_hits(line, rules):
                        hits.append((rel, i, reason))
    return hits


def main(argv=None):
    ap = argparse.ArgumentParser(description="发布前隐私自检")
    ap.add_argument("root", nargs="?", default=".", help="要检查的目录，默认当前目录")
    ap.add_argument("--rules", default=None,
                    help="本地规则文件路径，默认 <检查目录>/.privacy_signatures.json")
    ap.add_argument("--hash", dest="hash_text", default=None,
                    help="输出给定文本的 SHA-256 签名后退出")
    ap.add_argument("--sign-from", dest="plaintext", default=None,
                    help="从仓库外明文清单生成哈希签名规则文件后退出")
    args = ap.parse_args(argv)

    if args.hash_text is not None:
        print(digest(args.hash_text))
        return 0
    if args.plaintext is not None:
        out = args.rules or os.path.join(args.root, DEFAULT_RULES)
        n = write_signatures(args.plaintext, out)
        print("[ok] 已生成 %d 条哈希签名 -> %s（请确认该文件不会被提交）" % (n, os.path.abspath(out)))
        return 0

    rules_path = args.rules or os.path.join(args.root, DEFAULT_RULES)
    rules = load_rules(rules_path)
    hits = check(args.root, rules)
    if hits:
        print("[x] 隐私检查未通过，发现 %d 处疑似敏感内容：" % len(hits))
        for rel, line, reason in hits[:50]:
            print("    %s:%d  %s" % (rel, line, reason))
        return 1
    print("[ok] 隐私检查通过：%s 中无数据文件、疑似本机私有路径或本地敏感签名" % os.path.abspath(args.root))
    return 0


if __name__ == "__main__":
    sys.exit(main())
