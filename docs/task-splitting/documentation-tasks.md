# 文档维护任务

从[文档索引](../README.md)和[修改规范](../development-workflow/change-policy.md)确定主说明页。跨目录仅维护必要的入口链接。现行接口和默认值需要对照实现。设计草图、未验证假设、历史命令及实测分别保留原有范围，注明有哪些后续变更。

纯文档修改可以在仓库根目录离线检查，无需编译。

```powershell
python -B scripts/check_doc_links.py
if ($LASTEXITCODE -ne 0) { throw 'Document link check failed' }
python -B scripts/check_cli_reference.py
if ($LASTEXITCODE -ne 0) { throw 'CLI reference check failed' }
```

- [链接检查](../../scripts/check_doc_links.py)核对本地 Markdown 链接、大小写与标题锚点。默认跳过本地历史归档，有对应资料时可加 `--with-archives`。外部网页、纯文本路径和代码块内的命令另行核对。
- [参数检查](../../scripts/check_cli_reference.py)比对参数名。别名、取值、互斥、默认和有效配置仍需读[解析、帮助及校验入口](../cli-reference.md#维护与复核)与相关源码。
- 新增或移动专题后核对入链、兼容入口、中文编码和相对路径，按[变更记录](../changes/README.md)留存核验结果和未覆盖项。
