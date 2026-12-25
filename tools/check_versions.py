#!/usr/bin/env python3
"""发布前版本号一致性校验（零第三方依赖）。

以 amplicon-variant-suite/.codebuddy-plugin/plugin.json 的 version 为唯一权威，
核对市场清单、分发清单、技能 SKILL.md 与市场源说明页的版本号。
不一致时打印差异并以退出码 1 结束。

用法：python tools/check_versions.py [仓库根目录]
"""
import json
import os
import re
import sys

SKILL_REL = "amplicon-variant-suite/skills/amplicon-variant-report/SKILL.md"


def marketplace_version(path):
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    return data["plugins"][0]["version"]


def collect(root):
    def p(*parts):
        return os.path.join(root, *parts)

    with open(p("amplicon-variant-suite", ".codebuddy-plugin", "plugin.json"), encoding="utf-8") as fh:
        plugin = json.load(fh)["version"]

    skill = open(p(*SKILL_REL.split("/")), encoding="utf-8").read()
    m = re.search(r"^version:\s*([0-9][^\s]*)\s*$", skill, re.MULTILINE)
    skill_ver = m.group(1) if m else "MISSING"

    html = open(p("index.html"), encoding="utf-8").read()
    m = re.search(r"<th>版本</th>\s*<td>\s*([0-9][^<]*?)\s*</td>", html)
    html_ver = m.group(1) if m else "MISSING"

    return {
        "plugin.json": plugin,
        ".codebuddy-plugin/marketplace.json": marketplace_version(p(".codebuddy-plugin", "marketplace.json")),
        "dist/marketplace.json": marketplace_version(p("dist", "marketplace.json")),
        SKILL_REL: skill_ver,
        "index.html": html_ver,
    }


def main(argv=None):
    root = argv[0] if argv else "."
    versions = collect(root)
    base = versions["plugin.json"]
    bad = {k: v for k, v in versions.items() if v != base}
    for k, v in versions.items():
        flag = "OK " if v == base else "DIFF"
        print("%-4s %-58s %s" % (flag, k, v))
    if bad:
        print("[x] 版本号不一致，权威版本为 %s" % base)
        return 1
    print("[ok] 版本号一致：%s" % base)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
