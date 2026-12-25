#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""维护入口工具：新建一个分析模块骨架并（可选）登记到 modules.json。

用法：
  python new_module.py <功能名> --desc "一句话说明" [--needs result,ref] [--no-register]

生成 <SCRIPTS>/analysis_modules/NN_<功能名>.py，pipeline.py 会自动发现执行。
"""
import argparse
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PLUGIN = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SCRIPTS = os.path.join(PLUGIN, "skills", "amplicon-variant-report", "scripts")
MODDIR = os.path.join(SCRIPTS, "analysis_modules")
TEMPLATE = os.path.join(MODDIR, "_template.py")
REGISTRY = os.path.join(SCRIPTS, "modules.json")


def normalize(name):
    s = re.sub(r"[^0-9A-Za-z]+", "_", name).strip("_").lower()
    if not s:
        raise ValueError("功能名规范化后为空")
    if s[0].isdigit():
        s = "m_" + s
    return s


def next_index():
    mx = 0
    if os.path.isdir(MODDIR):
        for fn in os.listdir(MODDIR):
            m = re.match(r"^(\d+)_.*\.py$", fn)
            if m:
                mx = max(mx, int(m.group(1)))
    return mx + 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="新建分析模块骨架并登记")
    ap.add_argument("name", help="功能名（kebab/snake/中文均可，会规范化为 snake_case）")
    ap.add_argument("--desc", default="自定义分析模块", help="一句话说明，写入 DESC 与注册表")
    ap.add_argument("--needs", default="", help="依赖的 ctx 键，逗号分隔，如 result,ref")
    ap.add_argument("--no-register", action="store_true", help="不写 modules.json，靠自动发现执行")
    args = ap.parse_args(argv)

    for p in (SCRIPTS, MODDIR, TEMPLATE):
        if not os.path.exists(p):
            print("[FAIL] 找不到插件脚本目录或模板：%s" % p, file=sys.stderr)
            return 2

    mid = normalize(args.name)
    idx = next_index()
    filename = "%02d_%s.py" % (idx, mid)
    target = os.path.join(MODDIR, filename)

    if os.path.exists(target):
        print("[FAIL] 目标文件已存在，拒绝覆盖：%s" % target, file=sys.stderr)
        return 1

    with open(TEMPLATE, encoding="utf-8") as fh:
        text = fh.read()
    needs = [x.strip() for x in args.needs.split(",") if x.strip()]
    # 精确匹配赋值行，避免误伤 docstring 里的说明文字
    text = text.replace('NAME = "__NAME__"', 'NAME = "%s"' % mid, 1)
    text = text.replace('DESC = "__DESC__"', 'DESC = "%s"' % args.desc.replace('"', "'"), 1)
    if needs:
        text = text.replace("NEEDS = []", "NEEDS = " + json.dumps(needs), 1)

    with open(target, "w", encoding="utf-8") as fh:
        fh.write(text)

    registered = False
    if not args.no_register and os.path.exists(REGISTRY):
        with open(REGISTRY, encoding="utf-8") as fh:
            reg = json.load(fh)
        mods = reg.setdefault("modules", [])
        if any(m.get("id") == mid for m in mods):
            print("[WARN] 注册表里已存在 id=%s，跳过登记" % mid)
        else:
            mods.append({
                "id": mid,
                "file": "analysis_modules/" + filename,
                "desc": args.desc,
                "enabled": True,
            })
            with open(REGISTRY, "w", encoding="utf-8") as fh:
                json.dump(reg, fh, ensure_ascii=False, indent=2)
                fh.write("\n")
            registered = True

    print("[OK] 已生成模块：%s" % target)
    print("     NAME=%s  DESC=%s  NEEDS=%s" % (mid, args.desc, needs))
    print("     注册表登记：%s" % ("是" if registered else "否（自动发现）"))
    print("\n下一步：")
    print("  1. 编辑 run(ctx) 实现功能，自定义参数从 ctx['extra'] 取（见 data-contract.md）")
    print("  2. python \"%s/pipeline.py\" --list" % SCRIPTS)
    print("  3. python \"%s/pipeline.py\" --only %s --result \"<结果目录>\" --ref \"<参考.fasta>\"" % (SCRIPTS, mid))
    print("  4. 按 extend-guide.md 升版本 + validate_plugin.py + register_plugin.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
