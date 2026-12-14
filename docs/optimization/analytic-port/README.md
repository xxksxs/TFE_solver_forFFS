# 解析端口模 (Analytic Port Mode, APM) 专题

本目录维护**解析端口模**方法的资料。模块名 `bpfem::apm`、CLI `--port-method analytic`。

> 这部分内容曾经放在 `../transfinite-element/` 目录、命名为 `bpfem::tfe`，但实际上不是真正的超限元方法。重命名后这里专放 APM，真正 TFE 在 `../transfinite-element/`。

## 文档列表

- **`theory-cn.md`**：原理、与 NPM 对比、实测数据、限制、待办。

## MVP 状态

通过以下 CLI 选项启用 APM。默认端口方法为 `numerical`。

```powershell
.\build\Release\bp_fem_solver.exe --basis-order 1 --port-method analytic
```

仅支持 TE10 主模，做"解析模 + FE L2 投影 + 单秩-1 端口算子"。等价于"换了端口模来源的 NPM"。

## 与 TFE 的关系

当前 `--port-method tfe --tfe-modes-per-port 1` 与 NPM 都使用端口网格求得的数值主模。小波导五点验证中，这两条路径的复数 S 参数一致。APM 使用解析 TE10 再投影到端口网格，模场和相位受面方向与离散投影约定影响。

如需多模端口建模，使用 `--port-method tfe`，详见 `../transfinite-element/`。
