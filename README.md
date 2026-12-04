# 《流形、场与演化：偏微分方程的物理图景、几何结构与计算实验》

本仓库包含全书八卷三十二章（共 257 幅高精度科学插图）的多格式出版工程：

- **Quarto Book 在线交互式电子书**：配置于 `_quarto.yml`，章节源码位于 `chapters/chap_1.qmd` 至 `chapters/chap_32.qmd`。
- **ElegantBook LaTeX 精装版**：主控文件 `main.tex`，分章源码位于 `tex/chap_1.tex` 至 `tex/chap_32.tex`。
- **原始 Markdown 与插图规格库**：`outline.md`、`chap_k.md`、`chap_k_fig.md` 与 `img/`。

## 本地预览与构建 Quarto Book

```bash
# 实时热重载预览
quarto preview

# 构建完整静态网站至 _book/
quarto render
```

## 发布至 GitHub Pages

1. 本仓库已通过 `gh-pages` 分支直接托管已构建的 `_book/` 静态站点。
2. 如需改用 GitHub Actions 自动构建，可将 `quarto/github-pages-workflow.yml` 复制到 `.github/workflows/publish.yml` 并在 **Settings → Pages** 中将 **Source** 切换为 **GitHub Actions**。
