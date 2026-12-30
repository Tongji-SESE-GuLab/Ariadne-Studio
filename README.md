# Ariadne Studio

在同一张结构图中完成单晶结构求解、精修、检查和报告。Ariadne Studio 默认用 [Ariadne Pro](https://github.com/Tongji-SESE-GuLab/Ariadne-pro) 求解与精修，用 [Ariadne Do](https://github.com/Tongji-SESE-GuLab/Ariadne-Do) 检查模型、分析反射和生成报告。内置 Rust 引擎也可以独立求解与精修。WebGL 视图显示热椭球、倒易点阵与电子密度。

[下载 v0.1.0](https://github.com/Tongji-SESE-GuLab/Ariadne-Studio/releases/tag/v0.1.0) · [macOS · Apple Silicon](https://github.com/Tongji-SESE-GuLab/Ariadne-Studio/releases/download/v0.1.0/Ariadne-Studio-0.1.0-macos-arm64.zip) · [Linux / WSL · x86_64](https://github.com/Tongji-SESE-GuLab/Ariadne-Studio/releases/download/v0.1.0/Ariadne-Studio-0.1.0-linux-x86_64.tar.gz) · [引擎配置](#计算引擎) · [Ariadne Do 操作与接口](docs/ariadne-do.md) · [从源码构建](#从源码构建)

![在结构上查找键长指令](docs/screens/guide.png)

## 打开应用

| 系统 | 操作 |
| --- | --- |
| macOS 14 及以上 | 解压后打开 `Ariadne Studio.app`。也可把结构文件拖到应用图标上。 |
| Linux | 解开 `.tar.gz`，进入目录后运行 `./ariadne-studio`。可用 `./install.sh` 添加当前用户的应用菜单入口。 |
| WSL | 运行 `./ariadne-studio --no-open`，把终端输出的完整链接粘贴到 Windows 浏览器。 |
| Windows | 从源码构建后，解压生成的 ZIP，运行 `Studio.cmd` 或 `ariadne-studio.exe`。 |

浏览器版在本机回环地址启动。每次启动生成独立的连接凭据。远程使用时可指定端口 `./ariadne-studio --no-open --port 8710`，在本机运行 `ssh -N -L 8710:127.0.0.1:8710 hostname`，用浏览器打开程序给出的完整链接。工作结束时从设置退出工作台，或在启动终端按 Ctrl+C。

## 第一次精修

1. 首次启动载入 Co110 示例。用“打开”同时选取自己的 `.res` 和 `.hkl`，或直接打开 CIF。可从文件列表切换项目。
2. 拖动旋转、滚轮缩放。默认显示 50% 概率热椭球。点选原子查看坐标、占位和热运动，点击 `ADP` 对照 Uij、Ueq、主轴和非正定提示。
3. 点视图左下角“指令”或按 ⌘/、Ctrl+/。输入用途或指令名，点图钉固定速查窗。选中两个原子后查 `DFIX`，用“选区”带入原子名和当前距离。确认目标值和标准差，再按回车执行。
4. 在“精修”中选择引擎和轮数。运行后对照 R1、wR2、GoF、Rint、Rσ 和差值峰谷，检查收敛状态和限制偏差，再采用需要的候选。输入 `restcheck` 可定位偏差最大的位点及对称副本。
5. 用“保存”保留 `.ariadne` 项目、反射和修改历史。用“导出”生成 SHELX、CIF、图像、表格、报告或项目 ZIP。撤销和重做可回到前一版模型。

## 查看精修结果

工作台、精修页和候选窗口都显示 R1 (gt)、wR2、GoF、Rint、Rσ、R1 (all)、Max peak、Min hole 和 RMS。选择“详情”查看数据完整度、反射和参数计数、非正定位点、峰谷坐标及最近原子。展开“精修前后对比”可逐项检查变化，导出 CSV 保留完整数值。

![Ariadne Pro 精修结果](docs/screens/refinement.png)

![精修指标与数据质量](docs/screens/quality.png)

单击 Max peak 或 Min hole，十字标记会落在差值图中的对应位置。来自 SHELXL 日志的峰谷保留其原始坐标。若文件只记录峰高，程序会重新搜索当前 Fo−Fc 图。图中显示的网格范围取采样点的最小和最大值，峰谷表则在局部极值周围进行二次插值。

在候选窗口也可以直接点峰谷。预览使用这次精修提交的反射、掩膜和计算得到的候选模型。十字旁标出峰高或谷深、最近原子及距离。可在侧栏改变等值面阈值、切换到纯结构视图或查看全部指标。按 Esc 返回计算结果，再决定是否采用。

![采用前检查差值峰与 C11 的距离](docs/screens/candidate.png)

![最深谷与相邻位点](docs/screens/difference.png)

Rint 衡量等价反射强度的一致性。点 Rint 打开贡献最大的 12 组反射，按各组在总绝对偏差中所占的比例排序。点 h k l 查看原始强度、σ、批次和行号。标为“无重复”时可加载未合并的 HKL。

![等价反射贡献](docs/screens/orbits.png)

点 Rσ 查看 10 个等体积分辨率段的 Rint、Rσ、CC½、平均 I/σ(I) 与完整度。点 d min 可打开该段的原始反射。CC½ 在每组内以固定种子随机划分观测，取两半强度均值的 Pearson 相关系数。原始指标、分段和等价组均可导出 CSV。

![分辨率分段](docs/screens/resolution.png)

在 Finder、macOS 文件菜单或命令行中单独打开 RES 时，程序会检查同名 HKL、FCF、FAB、LST 和 CIF。浏览器内可多选文件，也可在“精修结果”下点“添加”。程序核对最终 R1、反射数等记录后读取同轮精修指标。CIF 里的 θ full 与 θ max 分别保留。星号标出补算值。用 `refstats -calc` 查看重算值并对照原始记录。独立 FCF 带有 Fo²、Fc 和相位时，可直接查看 Fo−Fc 峰谷。

精修结果包含可用的观测反射 wR2、参数秩、自由度、最大和平均位移/σ 及相关参数。Ariadne Pro 以末轮求解器接受的最后两个不同参数向量之差除以最终标准不确定度，取绝对值统计。参数表采用求解器的独立参数名称。点开“参数相关性”查看 |r| 大于 0.70 的组合。

接口 `refinement-summary` 返回指标、来源、单位和峰谷定位信息。`metrics.residual` 按最深谷、最高峰的顺序保存。`stats.shells` 和 `stats.rint_groups` 对应上述两张表。用 `reflections` 的 `shell` 参数选择第 1 到 10 段，或用 `hkl` 与 `equivalent: true`、`merge_only: true` 检索一组参与合并的记录。

### 精修参数与标准不确定度

点“参数与误差”或输入 `查看精修参数`、`refparams`。整体参数表对照提交值、候选值、标准不确定度、变化量和来源。这里的强度比例 k 对应 SHELX 振幅比例 OSF 的平方。模型带有自由变量、消光、SWAT 或孪晶时，表格会显示相应的 FVAR、EXTI、SWAT.g、SWAT.U 和各畴分数。权重区可以复制采用或建议的完整 WGHT 指令。

![精修参数、权重和末步位移](docs/screens/parameters.png)

在“末步位移”搜索 `C11.`，即可查看对应的独立参数。默认按 |位移 / σ| 降序，也可以按名称或求解器顺序排列。位移保留正负号。采用结果后，这些数值随精修版本保存。SHELXL 的全矩阵 Flack x、Parsons 商法结果及 CIF 报告值按来源分别保存。

“导出参数 CSV”保留整体参数、精修设置、独立参数和相关系数。HTML、Word 及表格报告也包含整体参数，表格 ZIP 中的 `Independent-parameters.csv` 提供各独立参数的末步增量和标准不确定度。开放接口 `refinement-summary` 与 `refinement-history` 的 `metrics.fit_parameters` 包含 `terms`、`shifts` 和 `correlations`。

### 逐步检查收敛

运行中点“任务”或输入 `查看精修进度`。任务卡显示权重轮次、已接受的步数、R1、wR2、GoF 和耗时。点开任务可以查看最近八条记录，点“后台运行”回到结构图。`停止精修` 会中断当前项目最近启动且仍在运行的精修，保留提交时的原模型。

![Ariadne Pro 运行中的拟合记录](docs/screens/progress.png)

点 GoF 或“收敛过程”。按模型更新顺序切换 wR2、R1、GoF、衍射 χ²、最大和平均位移 / σ。点图上的点能查看对应参数，正值跨度大时可打开对数轴。采用后输入 `查看收敛过程` 或 `refcycles`，也可以在精修历史里查看旧版本。导出的逐步 CSV 包含每轮起点和求值次数。

![Co110 精修的四轮权重和 11 次参数更新](docs/screens/cycles.png)

`refine pro 8` 设置每轮权重最多 8 次函数求值。W2、W3 等标记新一轮的起点，同一轮内的实线连接求解器接受的更新。换权重后，即使坐标相同，wR2 也可能改变。`refine rust 8` 和 `refine shelxl 8` 设置迭代上限。`refine 0` 对当前结构计算一次。

接口 `refinement-summary` 里的 `metrics.trace.rows` 依次保存各步。`stage` 为 `initial`、`weights` 或 `step` 时分别代表起始模型、新一轮的起点和实际更新。旋转扫描使用 `scan`，仅含外层结果的记录使用 `outer`。Pro 和 Rust 的位移以末轮标准不确定度归一化。SHELXL 的位移使用当轮日志，更新后的 wR2 和 GoF 从下一轮开始前或最终评估处读取。

#### 在程序中获取进度

Python 可调用 `app.run("refine", on_progress=lambda p: print(p["step"], p["wr2"]))`，JavaScript 使用 `await app.run('refine', {}, {onProgress: p => console.log(p.step, p.wr2)})`。对已在后台运行的任务也可把回调传给 `wait`。客户端轮询时依次发送新读数，完整数据由任务结束后的 `model.metrics.trace` 提供。

`jobs` 提供每个运行中任务的 `progress.latest`。`job-progress` 和 `job` 接收 `id`，另返回最近 32 条 `progress.recent`。`SetOlex2RefinementListener(off)` 隐藏本项目的实时数据，`SetOlex2RefinementListener(on)` 重新开启。`WaitFor refine` 绑定当前项目最近提交的精修任务，`WaitFor process` 可等待任一类型的最近任务。

自定义精修引擎可以在任务工作目录中追加 `progress.jsonl`，每个已接受的点写一行 UTF-8 JSON 并及时刷新。`cycle` 指权重轮次，`step` 指该轮内的步数，二者和 `stage` 共同标识一个点。R 因子使用小数。

```json
{"stage":"step","cycle":1,"step":1,"evaluations":2,"r1_gt":0.031154,"r1_all":0.040888,"wr2":0.082102,"gof":0.7779}
```

### 逐反射检查

点 wR2 或输入 `查看异常反射`。图上的 z = √w (Fo² − Fc²)，分辨率和计算振幅两种横轴都可以使用。切到“Fo 与 Fc”可对照实测与计算振幅。点散点或 h k l 查原始观测。按分组统计可比较 ΣFo² / ΣFc²、R1、wR2 和各组 χ² 占比。

![按分辨率检查逐条反射](docs/screens/agreement.png)

输入 `outliers 3` 查看 |z| ≥ 3 的记录，`outliers -sigma` 按 |Fo² − Fc²| / σ(Fo²) 排序。Co110 在 Ariadne Pro 精修 8 轮后，加权偏差最大的一组是 1 4 6，可以找到 HKL 第 6027–6030 行。检查原始数据后，按“填入指令栏”准备相应的 OMIT 指令。

Ariadne Pro 与 Rust 的末轮精修强度表随项目保存。HKLF 5 的每个重叠组贡献一个偏差。用 `outliers -calc` 按当前模型重新计算。接口 `refinement-residuals` 支持 `preview_id` 及分页、排序和筛选。以 `index` 指定精修记录时，`originals` 返回参与该条观测的原始 HKL 行。

### 查看历次精修

在精修结果标题旁点“历史”或输入 `refhistory`。选择趋势指标，点数据点切换版本，选择对照版本后展开“逐项对照”。权重、反射筛选、空间群或合并方式发生变化时，曲线用虚线连接。保存的项目保留精修历史，仍有快照的版本可以连同原始反射一起恢复。输入 `refhistory restore 2` 可恢复 v2，再用 `undo` 撤销。

![改变权重前后的差值峰趋势](docs/screens/history.png)

接口 `refinement-history` 返回采用记录、上游版本和可恢复的版本号。对本次会话中的候选，把任务 ID 作为 `preview_id` 传给 `refinement-summary` 或 `reflections`，即可读取对应的计算结果与反射。下面的 Python 示例在采用前检查最大残余峰。

```python
from ariadne_studio import Studio

with Studio() as app:
    app.load("examples/Co110.res", "examples/Co110.hkl")
    job = app.run("refine", options={"cycles": 8})
    q = app.refinement_summary(preview_id=job["id"])
    m = q["metrics"]
    print(m["r_int"], m["residual"][1], q["unit"], m["residual_sites"][1])
    scene = app.call("preview", id=job["id"], difference=True)
    print(scene["grid"]["dims"])
    page = app.refinement_residuals(preview_id=job["id"], min_abs=3)
    print(page["selected"]["n"], page["selected"]["share"])
    if page["rows"]:
        top = page["rows"][0]["index"]
        print(app.refinement_residuals(preview_id=job["id"], index=top)["originals"])
```

### 导入外部精修参数

从项目名称旁的下拉菜单选择“导入精修参数”，可读取 RES、INS、CIF、Studio JSON、Ariadne Pro 的 `response.json` 和 `.ariadne` 项目。也可在“项目文件”中打开文件的更多操作，或输入 `@update 结果.res -preview`。按原子名和残基编号配对后，程序会核对元素、晶胞、空间群操作及自由变量。需要保留当前占位和 ADP 时，勾选“只更新坐标”或用 `@update 结果.res -xyz`。

![核对导入前后的精修指标和位点变化](docs/screens/update.png)

“原记录”保留文件或上次精修的值。“当前重算”和“导入后”使用当前反射和同一差值图网格，重新拟合整体比例因子。GoF 的参数计数使用 Rust 引擎按现有约束构造的独立参数。若更新了 WGHT，导入后的 wR2 和 GoF 会使用新权重。点“导出位移 CSV”可保存所有数值发生变化的位点、导入前后分数坐标、笛卡尔位移、占位和张量变化。

采用后保留当前项目的反射、限制和测量。输入模型含完整坐标协方差时，程序按本项目位点顺序重排。旧 Q 峰随模型更新，文件提供的新 Q 峰会随全参数导入。输入 `undo` 可恢复。

```python
with Studio("sample.res", "sample.hkl") as app:
    version = app.guard()
    preview = app.update_parameters("response.json", **version)
    print(preview["maximum"], preview.get("evaluation", {}).get("residual"))
    # 核对变化后使用同一版本号提交
    result = app.update_parameters("response.json", apply=True, **version)
```

HTTP 和 MCP 的 `update-preview`、`update` 接收 `files` 数组及可选的 `block` 和 `options`。项目内文件使用 `manage-file`，传入 `action` 和 `source`。JavaScript 使用 `updateParameters(file, {apply, xyzOnly, ...version})`。

## 指令示例

下列示例都可在 Co110 示例中试用。标准差随目标值的末位小数解释，距离单位为 Å。

| 目的 | 可输入的文本 |
| --- | --- |
| 查看热运动 | `显示 75% 热椭球` |
| 固定坐标 | `固定 Co 的坐标` |
| 记录键长 | `记录 CO 和 N21 的键长为 D1` |
| 限制键长 | `CO-N21=1.97(2)` 或 `DFIX 1.97 0.02 CO N21` |
| 设置相似片段 | `same 2 C13 C14 C15 C16 C23 C24 C25 C26` |
| 检查限制 | `检查精修限制` |
| 只计算初始模型 | `refine 0` |
| 精修 | `用 Ariadne Pro 精修 8 次`、`refine pro 8` 或 `refine rust 8` |
| 精修指标 | `查看精修结果`、`Rint`、`Max peak` 或 `refstats` |
| 分辨率与数据质量 | `分辨率统计` 或 `refstats -shells` |
| 反射贡献 | `哪些反射影响 Rint` 或 `refstats -groups` |
| 差值密度 | `计算差值图` |
| 用 Ariadne Do 检查结构 | `用 Do 检查结构` 或 `do check` |
| 检查反射与合并统计 | `do xprep` |
| 生成离线检查报告 | `用 Do 生成报告` 或 `do report experiment` |
| 用 Ariadne Do 精修 | `用 Do 精修 8 轮` 或 `refine do 8` |

多个操作可用 `>>` 连接成一条记录。用 `undo` 撤销整组。完整命令、语法、例子和关键词见 [命令表](assets/commands.tsv)。也可在终端运行 `ariadne-studio commands 占位`。

### 执行命令脚本

输入 `script` 打开编辑器，选择示例或导入 `.oxm`、`.ascr`、`.mac`、`.olx` 和 `.txt` 文件。预览逐行显示受影响的位点、指令变化与计算结果，执行后用一次 `undo` 可撤回整组编辑。单个脚本可混用中文、简写和 SHELX。`$1`、`$2` 按顺序引用参数。

```text
# 用 Co110 的 CO 和 N21 作演示
sel CO N21
记录 CO 和 N21 的键长为 D1
CO-N21=1.97(2)
显示 65% 热椭球
labels selection
restcheck
```

使用 `run 文件名 参数` 运行项目内脚本。接口 `script` 接收 `source`、`args` 和 `dry_run`。设 `dry_run` 为 `true` 可预览。接口 `save-script` 将文本写入指定的项目路径。

## 从源码构建

使用 Rust 1.88 或更高版本、系统编译工具和 Python 3.10 或更高版本。进入含 `Cargo.toml` 的源码目录。

```sh
# macOS，需要 Xcode Command Line Tools
python3 platform/macos/bundle.py

# Linux 或 WSL，需要 C 链接器
bash platform/linux/build.sh

# 在任一平台编译命令行与浏览器版本
cargo build --release --locked
```

Windows 使用 MSVC Rust 工具链和 Visual Studio C++ Build Tools。在 Developer PowerShell 运行 `.\platform\windows\build.ps1`。平台打包输出到 `dist`。

## 计算引擎

在“设置”中查看本机引擎，也可以从命令行运行 `ariadne-studio engines`。Studio 把每次提交的结构、反射和精修指令写入独立的任务目录。候选结构可预览和比较，点“采用”后进入项目历史。

### Ariadne Do

从 [Ariadne Do 0.3.0](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/tag/v0.3.0) 下载对应平台的包，解压后在 Do 目录执行 `./install.sh`。Studio 启动时会查找 `~/CrystallographyPrograms/ariadne-do/bin/ariadne-do`、`~/.local/bin` 和 `PATH`。自定义安装可通过环境变量 `ARIADNE_DO` 或 `~/.ariadne-studio/config.json` 中的 `paths.ariadne-do` 指定可执行文件的绝对路径。WSL 使用 Linux 版引擎。

在“检查”面板点“Ariadne Do”，或在指令栏输入 `do check`。用 `do xprep` 检查反射合并与分辨率分段，用 `do report` 生成 HTML、告警表与 VRF 答复文件。精修面板也可以选择 Ariadne Do。完整的 23 项操作、联合精修和脚本示例见 [Ariadne Do 指南](docs/ariadne-do.md)。

### Ariadne Pro

已有本地 [Ariadne Pro](https://github.com/Tongji-SESE-GuLab/Ariadne-pro) 安装时，Studio 会查找 `~/CrystallographyPrograms/ariadne-pro-env`。自定义安装可指定 `ARIADNE_PRO_PYTHON` 为可执行的解释器路径，`ARIADNE_PRO_HOME` 指向包含 `native/src/ariadne_xtal` 的根目录。也可以用已有的 Ariadne Pro 套件做一次本地关联。

```sh
python3 tools/link_pro.py path/to/kit.zip --interpreter /path/to/python
ariadne-studio engines
```

解释器需安装套件中列出的 Python 依赖。工具把所需模块和关联信息写入用户目录下的 `.ariadne-studio/engines/ariadne-pro`。在 Linux 或 WSL 中可用上述解释器运行 `tools/build_pro_linux_kernel.py` 构建可选 C++ 加速内核。

### 其他程序

SHELXT、SHELXS、SHELXL、PLATON、NoSpherA2 和 Olex2 console 使用本机可执行文件。可用 `config.json` 的 `paths` 指定绝对路径。自定义引擎通过 [插件清单](sdk/plugins/manifest.json) 声明操作与参数。

## 批处理与开放接口

将应用的可执行文件所在目录加入 PATH，或在下列命令中填写实际路径。macOS 包内程序为 `Ariadne Studio.app/Contents/MacOS/ariadne-studio`。

```sh
ariadne-studio run examples/Co110.res examples/Co110.hkl \
  -c "记录 CO 和 N21 的键长为 D1" -c "refine rust 8" --apply -o refined.ariadne
ariadne-studio run refined.ariadne -c "restcheck" --json
ariadne-studio convert refined.ariadne -o refined.cif --format full-cif
ariadne-studio schema > openapi.json
```

命令行用 `--apply` 采用计算产生的候选。`-o` 默认保留已有同名输出。`--overwrite` 可明确指定覆盖输出。进程接口包括 `stdio`、`mcp` 与本机 HTTP。示例见 [Python](sdk/python/ariadne_studio.py)、[JavaScript](sdk/js/ariadne-studio.mjs) 和 [引擎插件](sdk/plugins/manifest.json)。

## 资料

- [工作台设计与操作](docs/design.md)
- [构建与测试](docs/development.md)
- [第三方组件许可](licenses)
- [晶体学与接口回归测试](https://github.com/Tongji-SESE-GuLab/Ariadne-Studio/tree/main/tests)
