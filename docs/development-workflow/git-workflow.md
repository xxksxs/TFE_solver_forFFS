# Git 变更与提交建议

从[编辑前准备](before-editing.md)确认实际分支、提交与已有工作。本轮差异按文件和改动段核对。工作树含未提交成果时，仅记录 HEAD 无法重建实验，另存参与构建的文件清单和摘要。

## 检查差异

```powershell
git status --short --branch --untracked-files=all
git diff --check
git diff --cached --check
git diff --stat
git diff --cached --stat
```

- 上述差异检查不含未跟踪文件的正文。新增代码、测试和夹具需另看内容与构建注册。遗漏路径可用 `git check-ignore -v -- <路径>` 定位规则。
- [忽略配置](../../.gitignore)区分生成目录与正式资料。[文件属性](../../.gitattributes)约定文本行尾和按字节保留的文件。AEDT、NGMesh、Origin 工程等按二进制处理。手工参考 CSV 通常按 LF 保存，依赖原始字节的夹具还应核对对应路径属性及检出后的哈希。
- 清单、日志和运行记录中可能包含本机路径与私有工程名。正式文档用相对路径和可替换的变量。原始证据保留在对应实验目录，分享副本先核查范围。

## 组织变更

需要提交时，建议让一项行为变化及其验证、说明和变更记录可单独审阅。按实际差异区分既有工作、此次修复和无关格式变动。记录默认值、兼容性和可复现命令，核对最终暂存内容。回退时根据本次增量恢复相应改动，保留其他工作与原始结果。

早期 `baseline-v1` 标签属于历史定位线索。旧版说明见[版本日志](../history/CHANGELOG.md)，现行变更见[变更索引](../changes/README.md)。
