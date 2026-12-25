# 扩展规范与维护流程

本文件是「维护和增加新分析功能」的完整说明。模块的接口与数据口径另见
`<REPORT>/references/data-contract.md`。

## 架构：三层入口

| 层 | 入口 | 作用 |
|---|---|---|
| 对话入口 | 本技能 `amplicon-variant-devkit` | 说"给这套流程加个 XX 功能"即可触发，按本文件执行 |
| 命令入口 | `scripts/new_module.py` 生成器 + `<SCRIPTS>/pipeline.py --list / --only` | 一条命令建骨架并登记、单跑验证 |
| 代码入口 | `<SCRIPTS>/analysis_modules/` + `_template.py` + `modules.json` | 新增功能 = 一个模块文件（+ 可选注册一行） |

`pipeline.py` 是**稳定不变**的调度器：以 `modules.json` 为主顺序，并自动把
`analysis_modules/` 下未登记、非下划线开头的 `.py` 追加到末尾。因此扩展不需要改调度器。

## 动作 A：新增一个分析功能

1. `python scripts/new_module.py <功能名> --desc "说明" --needs result,ref`
   - 生成 `<SCRIPTS>/analysis_modules/NN_<功能名>.py`，内容来自 `_template.py`；
   - 在 `modules.json` 追加 `enabled: true` 记录。
2. 实现 `run(ctx)`：
   - 元数据 `NAME` / `DESC` / `NEEDS` 已填好；
   - 返回 `{"ok": bool, "outputs": [...], "message": str}`；
   - 自定义参数只从 `ctx["extra"]` 取（命令行 `--set KEY=VALUE`），值是字符串，模块内自行转型；
   - 需要独立脚本时放 `<SCRIPTS>/`，用 `os.path.join(ctx["script_dir"], "xxx.py")` + `sys.executable` 调用。
3. 验证：
   ```bash
   python "<SCRIPTS>/pipeline.py" --list                 # 新模块可见
   python "<SCRIPTS>/pipeline.py" --only <功能名> --result "<结果目录>" --ref "<参考.fasta>" --set k=v
   python "<SCRIPTS>/pipeline.py" --result "<结果目录>" --ref "<参考.fasta>"   # 全链路
   ```
4. 升版本 → 校验 → 注册 → 同步项目脚本副本（见动作 D、E）。

模板模块默认 `ok=False`（提示"尚未实现"），实现前跑会显示 `[WARN]`，属预期。

## 动作 B：修改现有功能

1. `pipeline.py --list` 找到 id，读 `analysis_modules/NN_<id>.py` 与它调用的核心脚本。
2. 只改要求改的部分，保持 `run(ctx)` 签名与返回结构。
3. 常见落点：
   - 配色/版式/交互：`amplicon_focus_report.py` 的 `SAMPLE_HTML` / `INDEX_HTML` 模板常量、`COLORS` / `CMAP_LO` / `CMAP_HI`；
   - 统计口径/过滤：`amplicon_longread.py`（`build_pileup()` / `call_variants()` / `write_outputs()`）；
   - 流程编排：只改对应模块文件，**不要**把新流程硬塞进 `pipeline.py`。
4. 用现有结果目录重跑出图，核对：
   - 图上数值与 `<sample>.focus.tsv` / `coverage.tsv` 一致；
   - 自包含 HTML 无占位符残留、内嵌 JSON 合法；
   - 可用 Node DOM-stub 执行 `<script>` 验证 SVG 元素数量与 JS 无异常。
5. 升版本 → 校验 → 注册 → 同步副本。

## 动作 C：启用 / 禁用 / 调顺序

编辑 `<SCRIPTS>/modules.json` 的 `modules` 数组：顺序即执行顺序，`enabled: false` 停用。
未在数组里的文件仍会被自动发现并追加到末尾。改完 `--list` 复核。

## 动作 D：升版本与重新上架（每次改动必做）

`plugin.json` 的 `version` **变化才触发更新**：修复升修订号（`1.0.0→1.0.1`），新增模块/组件升次版本号（`1.0.0→1.1.0`）。

```bash
PKG="<WorkBuddy 安装目录>/resources/app.asar.unpacked/resources/plugins/workbuddy-builtin/skills/plugin-creator/scripts"
PLUGIN="<本地插件目录>/amplicon-variant-suite"
python "$PKG/validate_plugin.py" "$PLUGIN"     # 必须无 ❌
python "$PKG/register_plugin.py" "$PLUGIN"     # 写入 workbuddy-plugins-local 市场
```

不要手工编辑 `marketplace.json`。不要改插件 `name`、插件目录名、已有技能目录名。

## 动作 E：同步项目脚本副本

`<本地脚本目录>` 下有一份脚本供 PyCharm 直接 Run。方向**以插件版本为准**：

```bash
SCRIPTS="$PLUGIN/skills/amplicon-variant-report/scripts"
cp "$SCRIPTS/amplicon_longread.py"      "<本地脚本目录>/"
cp "$SCRIPTS/amplicon_focus_report.py"  "<本地脚本目录>/"
diff -q "$SCRIPTS/amplicon_longread.py" "<本地脚本目录>/amplicon_longread.py"
```

注意 `amplicon_focus_report.py` 顶部 `CONFIG_*` 默认值指向本机旧数据；给其它数据用时必须显式传 `--result` / `--ref`。

## 约束与常见坑

- 只用 Python 标准库；本机无 numpy/matplotlib/R，出图用自包含 HTML/SVG。
- 不要在插件目录内写分析结果（安装目录只读），输出一律到 `ctx["result"]` / `ctx["outdir"]`。
- 比例口径：`pct_X = X/depth*100`（A/C/G/T/N 合计 100%），`pct_del/ins` 单独算；`coverage.tsv` 整数计数是最高精度来源。
- `variantFrq.txt` 参考碱基恒置 0（兼容旧 awk），不是完整碱基比例；要用 `coverage.tsv`。
- 坐标 1-based 含端点；样本按名称末尾数字自然排序。
- 包内不得出现密钥、令牌、证书；涉及删除/覆盖用户结果先确认。
- 插件目录 `${PLUGIN_ROOT}` 更新后会变，任何运行时状态不要放里面。

## 如需公开发布

本插件注册在**本地市场** `workbuddy-plugins-local`，可在 WorkBuddy 插件管理里安装启用。
若要发布到社区/插件广场供其他用户获取，需要额外的公开上架流程；本地插件规范不支持引用开放平台上架的连接器，也不含 hooks/commands/agents 等组件。
