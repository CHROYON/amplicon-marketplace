"""分析模块模板。

复制本文件、改名（建议 NN_<功能名>.py），实现 run(ctx) 即会被 pipeline.py 自动发现。
new_module.py 会自动填充下面的 NAME / DESC 值并写入 modules.json。

接口约定详见 ../references/data-contract.md。
"""
import os

NAME = "__NAME__"
DESC = "__DESC__"
NEEDS = []  # 本模块依赖的 ctx 键，例如 ["result", "ref"]；缺任一键时 pipeline 会跳过并提示


def run(ctx):
    """执行本模块。

    ctx: dict，见数据契约。常用字段：
        ctx["script_dir"]  核心脚本所在目录（scripts/）
        ctx["result"]      结果目录（coverage.tsv 所在）
        ctx["ref"]         参考 FASTA 路径
        ctx["start"] / ["end"] / ["pos"]   聚焦坐标（int）
        ctx["outdir"]      报告输出目录
        ctx["extra"]       自定义键值（命令行 --set KEY=VALUE 注入）

    返回 dict：
        {"ok": bool, "outputs": [生成的文件或目录路径...], "message": str}
    """
    # ---- 在此实现分析逻辑 ----
    # 调用同目录核心脚本的写法：
    # import subprocess, sys
    # script = os.path.join(ctx["script_dir"], "my_script.py")
    # subprocess.run([sys.executable, script, "--result", ctx["result"]], check=True)
    #
    # 本模块自定义参数从 ctx["extra"] 取，例如 ctx["extra"].get("min_vaf", 0.01)

    return {
        "ok": False,
        "outputs": [],
        "message": "模板模块尚未实现，请编辑 run(ctx)",
    }
