---
name: amplicon-variant-devkit
description: 扩增子变异分析套件的维护与扩展入口。当用户要求"给这套流程增加一个新的分析功能/新图表/新统计""看看有哪些分析模块""改一下某个图或某个脚本""把项目里的脚本同步到插件""升级版本/重新上架插件"，或要登记、启用、禁用某个分析模块时使用。负责新增分析模块、修改现有实现、维护 modules.json 注册表、同步脚本副本、提升版本与重新校验注册。日常只是跑数据分析请用 amplicon-variant-report 技能。
---

# Amplicon Variant Devkit（维护与扩展入口）

这是本插件**单独提供**的第二个入口：只负责"养"这套流程，不负责日常跑数据。

- 日常分析 → `amplicon-variant-report`
- 增加/维护功能 → 本技能

插件根目录记为 `<PLUGIN>`：
`~/.workbuddy/plugins/marketplaces/workbuddy-plugins-local/amplicon-variant-suite`
运行入口技能目录记为 `<REPORT>`：`<PLUGIN>/skills/amplicon-variant-report`
核心脚本目录 `<SCRIPTS>` = `<REPORT>/scripts`。

必读：`<REPORT>/references/data-contract.md`（模块接口与数据口径）、本技能 `references/extend-guide.md`（扩展规范与维护流程）。

## 一、查看现状

```bash
python "<SCRIPTS>/pipeline.py" --list
cat "<SCRIPTS>/modules.json"
```

`--list` 会同时列出注册表里的模块和 `analysis_modules/` 下**未登记但被自动发现**的模块。

## 二、增加一个新的分析功能（最常用）

用生成器一条命令建骨架并登记，避免手改注册表：

```bash
python scripts/new_module.py <功能名> --desc "一句话说明" [--needs result,ref] [--no-register]
```

- 自动在 `<SCRIPTS>/analysis_modules/` 生成 `NN_<功能名>.py`（序号取现有最大值 +1），内容来自 `_template.py`，已填好 `NAME`/`DESC`/`NEEDS`。
- 默认在 `modules.json` 追加一条 `enabled: true` 记录（`--no-register` 可跳过登记，靠自动发现执行）。
- 文件已存在时报错退出，不会覆盖。

然后：

1. 按 `data-contract.md` 实现该模块的 `run(ctx)`；自定义参数一律从 `ctx["extra"]` 取（命令行 `--set KEY=VALUE` 注入）。
2. 单跑验证：`python "<SCRIPTS>/pipeline.py" --only <功能名> --result "<结果目录>" --ref "<参考.fasta>" --set xxx=yyy`
3. 全链路验证：`python "<SCRIPTS>/pipeline.py" --result "<结果目录>" --ref "<参考.fasta>"`，确认 `--list` 里新模块出现、执行日志为 `[OK]`。
4. 若新功能带独立脚本，把脚本放 `<SCRIPTS>/`，模块内用 `os.path.join(ctx["script_dir"], "<脚本>")` 调用。
5. 按 `extend-guide.md` **升版本并重新校验注册**，并同步项目目录里的脚本副本。

**调度器 `pipeline.py` 不需要改**：新功能 = 一个模块文件（+ 可选注册一行）。

## 三、修改现有分析功能

1. 从 `--list` 找到模块 id，读 `<SCRIPTS>/analysis_modules/NN_<id>.py` 及其调用的核心脚本。
2. 只改要求改的部分，保持数据契约与 `run(ctx)` 返回值结构不变。
3. 改配色/布局类需求通常在 `amplicon_focus_report.py` 的 HTML/JS 模板常量（`SAMPLE_HTML` / `INDEX_HTML`）里；改统计口径在 `amplicon_longread.py`。
4. 用现有结果目录重跑出图验证（Node DOM-stub 或直接打开预览），核对数值与 TSV 一致。
5. 升版本、校验、注册、同步副本。

## 四、启用 / 禁用 / 调整顺序

编辑 `<SCRIPTS>/modules.json`：`enabled` 控制启停，`modules` 数组顺序即执行顺序。未登记的文件会被自动发现并追加到末尾。改完 `--list` 复核。

## 五、同步脚本副本

项目目录 `<本地脚本目录>` 下也有一份脚本（PyCharm 直接 Run 用）。改完插件内脚本后，把对应文件复制过去保持一致：

```bash
cp "<SCRIPTS>/amplicon_longread.py" "<本地脚本目录>/"
cp "<SCRIPTS>/amplicon_focus_report.py" "<本地脚本目录>/"
```

用 `diff -q` 确认一致。**方向以插件版本为准**，避免两份分叉。

## 六、升版本与重新上架（每次改动必做）

`plugin.json` 的 `version` 变化才触发更新：修复升修订号、新增组件/模块升次版本号。

```bash
PKG="<WorkBuddy 安装目录>/resources/app.asar.unpacked/resources/plugins/workbuddy-builtin/skills/plugin-creator/scripts"
python "$PKG/validate_plugin.py" "<PLUGIN>"
python "$PKG/register_plugin.py" "<PLUGIN>"
```

校验通过（无 ❌）后注册到本地 `workbuddy-plugins-local` 市场；不要手工编辑 `marketplace.json`。

## 边界与安全

- 不要改插件 `name`、插件目录名、已有技能目录名——它们是身份标识。
- 不要在插件目录内写分析结果；输出一律写到用户给的 `--result` / `--outdir`。
- 涉及删除、覆盖用户结果目录的操作，先向用户确认。
- 包内不得出现任何密钥、令牌、证书。
- 只用 Python 标准库，出图用自包含 HTML/SVG（本机无 numpy/matplotlib/R）。
