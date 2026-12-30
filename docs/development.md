# 构建与测试

Rust 1.88+、系统 C/C++ 链接工具与 Python 3.10+ 可用于构建。界面和晶体学数据表随二进制文件编译。常规构建直接读取 `ui/` 和 `assets/`。构建命令从仓库根目录运行。

## 源码结构

| 位置 | 用途 |
| --- | --- |
| `src/crystal.rs`、`src/io/`、`src/reflections.rs` | 晶体模型、文件格式和反射处理 |
| `src/native/`、`src/engine/` | Rust 求解与精修、Ariadne Pro 和 Do 以及其他本机程序的适配 |
| `src/quality/`、`src/quality.rs` | 精修指标、参数、收敛记录和逐反射偏差 |
| `src/edit/`、`assets/commands.tsv` | 编辑事务、自然语言、命令和速查说明 |
| `src/service.rs`、`src/api.rs`、`src/protocol.rs` | 共享服务、OpenAPI、stdio 和 MCP |
| `ui/`、`platform/` | WebGL、交互与桌面入口 |
| `sdk/` | Python、JavaScript 客户端和插件示例 |
| `tests/`、`tools/` | 回归测试、参考数据生成和打包 |

## 开发

```sh
cargo build --release --locked
./target/release/ariadne-studio --no-open --ui-dir ui
```

用终端给出的完整链接连接当前会话。开发时 `--ui-dir ui` 使程序从磁盘读取前端，每次修改后可刷新页面。常规启动使用编译时嵌入的资源。要隔离项目缓存、插件和任务文件，可以将 `ARIADNE_STUDIO_HOME` 指向一个新的工作目录。

## 回归测试

```sh
cargo test --release --locked
```

测试默认使用仓库的 Co110 数据和合成算例。可选的外部数据检查从环境变量 `S` 指定的样例目录读取文件。

安装 [Ariadne Do](ariadne-do.md) 后，可单独运行 5 项 Do 测试。自定义安装时，`ARIADNE_DO_NI` 指向包含 `model.cif` 和 `overlap.hkl` 的 `examples/hklf5` 目录。

```sh
cargo test --release --locked --test ariadne_do -- --include-ignored
```

已配置 Pro、Do 和 Do 的 Ni 示例时，可同时运行引擎测试与工作台回归。下列命令让外部程序测试选择 Pro 的读取、精修和求解。

```sh
VERIFY="ariadne-pro:inspect ariadne-pro:refine ariadne-pro:solve" \
  cargo test --release --locked --no-fail-fast -- --include-ignored
```

用 Python 标准库测试本地进程、HTTP、MCP 和示例插件。安装 Node.js 18+ 后，该脚本也会调用 JavaScript 客户端。

```sh
ARIADNE_STUDIO_BIN="$PWD/target/release/ariadne-studio" python3 tools/test_clients.py
```

## 打包

| 目标 | 在对应系统执行的命令 |
| --- | --- |
| macOS 14+ | `python3 platform/macos/bundle.py`，然后运行 `python3 tools/package.py macos` |
| Linux / WSL | `bash platform/linux/build.sh` |
| Windows | 在有 MSVC 和 Rust 工具链的 Developer PowerShell 中运行 `.\platform\windows\build.ps1` |
| 源码 | `python3 tools/package.py src` |

产物写入 `dist/`。二进制压缩包附带示例、SDK、`sdk/openapi.json`、命令表、说明和组件许可。引擎读取当前用户的本机安装。自定义引擎可在 `~/.ariadne-studio/plugins/<id>/manifest.json` 声明程序位置与参数，示例见 `sdk/plugins/`。
