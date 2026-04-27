# advance-crypto

基于迹函数的 Reed-Solomon 单节点修复课程项目。

项目包含：

- `rs_repair_tool.cpp`：C++ 核心算法实现
- `server.py`：本地 HTTP 服务，连接前端和 C++ 后端
- `index.html` + `app.js` + `styles.css`：交互式前端页面
- `ppt.html`：课程展示网页
- `.github/workflows/deploy-pages.yml`：自动部署 `ppt.html` 到 GitHub Pages

本地运行：

```bash
python3 server.py 8001
```

打开：

```text
http://127.0.0.1:8001
```
