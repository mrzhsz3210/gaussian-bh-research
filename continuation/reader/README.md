# 未发布续稿的维护入口

[暂停位置和未决问题](../PROGRESS.zh-CN.md) · [中文导读](../README.zh-CN.md) · [交叉核验](../audit.md)

阅读现成的 index.html 或 PDF 不需要安装依赖。重建时在独立副本中进行，保留原有稿件和记录。

## 数学复算

在上级目录用 Python 3.12 安装 requirements.txt，运行 python -B reproduce.py --all --logs new-results。输出目录需为新路径。用 logs 下同名记录复核各段常数，注意每一列的缩放单位。终端汇总应显示 24 次通过。不要关闭 Python 断言。

可选找表另需 SciPy。本次使用 1.17.0。运行 python -B price_search.py another.json，提供一个未使用的文件名。程序先找候选，再做整数和连续角度核验。优化器可能找到不同但可行的表。主核验读取 aligned.json，不要求重现同一份优化器输出。

## 离线页面与 PDF

本次使用 Node.js 24、KaTeX、markdown-it 和 Playwright。在本目录运行 npm ci。可用环境变量 BH_BROWSER 指定本机 Chromium 系浏览器可执行文件，也可使用 Playwright 已安装的 Chromium。BH_WORK 可指定已存在的临时输出目录来保存截图及分页报告。

~~~sh
npm run build
npm test
npm run print
~~~

build.cjs 从上级目录读取 12 章 Markdown、核验源码、证书和 24 份记录，生成上级目录的 index.html。check.cjs 测桌面和窄屏，检查公式、导航和数字演示。print.cjs 读取该页面，使用 print-front.html 和 print.css 排版并生成上级目录中的中文 PDF。字体和浏览器会影响分页。此次使用思源宋体系列和微软雅黑，成稿 49 页。重建后还需核查中文、长公式、链接和表格。
