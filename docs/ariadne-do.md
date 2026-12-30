# 在 Ariadne Studio 中使用 Ariadne Do

Studio 默认把结构求解与精修交给 Ariadne Pro，把结构检查、反射统计和离线报告交给 Ariadne Do。两者都读取提交任务时的项目副本。在精修面板选择 Ariadne Do，或在本次指令中写入 `do`，即可用 Do 直接精修。

## 连接本机引擎

1. 下载 [Ariadne Do 0.3.0](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/tag/v0.3.0) 并解压。在 macOS 或 Linux 的 Do 目录中运行 `./install.sh`。WSL 使用 Linux 版。
2. 重新打开 Studio，在设置中找到 Ariadne Do。可用 `do doctor` 查看 Do 版本和可用计算后端。
3. 打开 `examples/Co110.res` 和 `examples/Co110.hkl`。输入 `用 Do 检查结构` 或点“结构检查”中的“Ariadne Do”。

已有安装可以设置环境变量 `ARIADNE_DO`，值为程序的绝对路径。通过 Finder 启动时，可以把下面的字段合并到 `~/.ariadne-studio/config.json`，把示例路径换成实际路径。Windows 的配置目录为 `%USERPROFILE%\.ariadne-studio`，程序路径中的反斜杠写作 `\\`。

```json
{
  "paths": {
    "ariadne-do": "/opt/ariadne-do/bin/ariadne-do"
  }
}
```

Studio 先读 `paths`，再读环境变量，最后查找本机安装目录和 `PATH`。运行 `ariadne-studio engines` 可以查看实际选择的路径、可用性、操作列表和各操作的 JSON 参数定义。已注册同名插件的安装保留原有插件。

## 常用任务

| 输入 | 结果 |
| --- | --- |
| `do check model` | 检查当前模型的几何、位移参数和对称性 |
| `do review experiment` | 汇总告警，核对反射及实验记录 |
| `do report experiment` | 生成 HTML、JSON、告警 CSV 和 VRF 答复文件 |
| `do xprep` | 查看 Rint、Rσ、CC½、完整度、分辨率分段和系统消光 |
| `do map difference observed` | 选取 I > 2σ(I) 的观测，计算差值图并输出 CCP4 |
| `do void -probe=1.2 -grid=0.2` | 用半径 1.2 Å 的探针和 0.2 Å 网格分析孔隙与通道 |
| `refine do 8 cpu` | 用 CPU 进行常规精修，最多 8 轮 |
| `joint-refine do 4 -same -fractions=0.6,0.4` | 用同相模型和给定初始畴分数进行 HKLF 5 联合精修 |

`do check` 默认检查模型。已有反射时 `do report` 默认检查结构和实验记录。可追加 `scientific`、`current` 或 `archive` 选择规则。报告在本机生成。打开任务可下载完整的 `do.json`，报告任务另提供 `report.html`、`report.json`、`alerts.csv`、`responses.json` 和 `reply.cif`。

联合精修前先核实各畴属于同一物相。`-same` 记录这项确认。畴分数从原畴开始依次填写，总和为 1。一个重叠组计为一条观测。任务返回候选结构、拟合参数、逐反射记录和 `fit.zip`。采用候选前可以检查 R1、wR2、GoF、Rint、差值峰谷及原子参数，采用后可用 `undo` 撤回。

## 操作表

输入 `do 操作名`，也可在 SDK 中传入表中的英文名称和 `engine="ariadne-do"`。

| 用途 | 操作 |
| --- | --- |
| 检查与报告 | `check`、`review`、`report`、`inspect`、`analyze`、`table` |
| 衍射与密度 | `xprep`、`reflections`、`map`、`patterson`、`powder`、`twin`、`absolute` |
| 模型与晶胞 | `geometry`、`coordination`、`void`、`stereo`、`symmetry`、`reduce` |
| 计算与环境 | `prepare`、`refine`、`joint-refine`、`doctor` |

## Python

从解压目录运行，把应用程序所在目录加入 `PATH`，或将 `ARIADNE_STUDIO_BIN` 设为程序路径。macOS 可指定 `Ariadne Studio.app/Contents/MacOS/ariadne-studio`。

```python
import sys
from pathlib import Path

sys.path.insert(0, "sdk/python")
from ariadne_studio import Studio

with Studio("examples/Co110.res", "examples/Co110.hkl") as app:
    version = app.guard()
    stats = app.run("xprep", engine="ariadne-do", **version)
    print(stats["details"]["ariadne_do"]["metrics"]["merge_Rint"])

    job = app.run("report", engine="ariadne-do", options={"mode": "experiment"}, **version)
    report = app.download("job", id=job["id"], name="report.html")
    with Path("Co110-review.html").open("xb") as file:
        file.write(report)

    fit = app.run("refine", engine="ariadne-do", options={"cycles": 8, "backend": "cpu"}, **version)
    q = app.refinement_summary(preview_id=fit["id"])
    print(q["metrics"]["r1"], q["metrics"]["residual"], q["unit"])
```

`residual` 中的两个值依次是最低谷和最高峰。可用 `app.call("apply", id=fit["id"], **version)` 把候选写回同一版本的项目。任务完成后若项目已经改变，重新提交即可按新版本计算。

## JavaScript、HTTP 和 MCP

```js
import { Studio } from './sdk/js/ariadne-studio.mjs'

const app = new Studio(process.env.STUDIO_URL)
const job = await app.run('xprep', {}, {engine: 'ariadne-do', wait: true})
console.log(job.details.ariadne_do.metrics.merge_Rint)
```

`STUDIO_URL` 使用当前会话的完整本机链接。HTTP 的 `POST /api/v1/run` 与 MCP 工具 `studio_run` 共享参数。下例提交差值图任务。

```json
{"engine":"ariadne-do","action":"map","options":{"map_type":"difference","selection":"observed"},"wait":true}
```

`result.details.ariadne_do` 提供版本、输入摘要、指标、告警与预览表。用 `download` 传入 `format="job"`、任务 `id` 和文件 `name` 读取完整附件。用 `job-map` 传入任务 `id`，即可把结果加载到提交计算时的项目版本。
