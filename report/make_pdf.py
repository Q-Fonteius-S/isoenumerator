"""把 report/report.md 生成 report/report.html 和 report/report.pdf。

零依赖：Markdown 转 HTML 是手写的行级解析器；PDF 用 Edge 无头模式
--print-to-pdf 打印（仅本机使用，不联网）。截图以 base64 内嵌进 HTML，
断网也能生成。

用法：
    py report/make_pdf.py               # 重新生成 report.html + report.pdf
    py report/make_pdf.py --html-only   # 只生成 report.html（浏览器预览用）
"""
import base64
import html as _html
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
MD_PATH = HERE / "report.md"
HTML_PATH = HERE / "report.html"
PDF_PATH = HERE / "report.pdf"

EDGE_CANDIDATES = [
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
]

MIME = {".png": "image/png", ".jpg": "image/jpeg", ".jpeg": "image/jpeg",
        ".svg": "image/svg+xml", ".gif": "image/gif"}

CSS = """
@page { size: A4; margin: 18mm 16mm 18mm; }
html, body { margin: 0; padding: 0; }
body { font-family: "Microsoft YaHei", "PingFang SC", "SimSun", sans-serif;
       font-size: 10.5pt; line-height: 1.7; color: #1a1a1a; }
h1 { font-size: 21pt; text-align: center; margin: 0 0 6px 0; }
h2 { font-size: 14pt; margin: 20px 0 8px; padding-bottom: 4px;
     border-bottom: 1.5px solid #666; page-break-after: avoid; }
h2:first-of-type { font-size: 12.5pt; text-align: center; color: #555;
     border: none; font-weight: normal; margin: 0 0 14px; }
h3 { font-size: 12pt; margin: 14px 0 6px; page-break-after: avoid; }
p { margin: 6px 0; text-align: justify; }
table { border-collapse: collapse; width: 100%; margin: 10px 0;
        font-size: 9.5pt; }
th, td { border: 1px solid #999; padding: 3px 7px; vertical-align: top;
         word-break: break-word; }
th { background: #eef1f5; font-weight: bold; }
tr { page-break-inside: avoid; }
pre { background: #f6f7f9; border: 1px solid #d5d8dd; border-radius: 3px;
      padding: 8px 10px; font-family: Consolas, "Courier New", monospace;
      font-size: 8.5pt; line-height: 1.45; white-space: pre-wrap;
      word-break: break-all; }
code { font-family: Consolas, "Courier New", monospace; font-size: 9pt;
       background: #f1f2f4; padding: 0 2px; border-radius: 2px; }
pre code { background: none; padding: 0; }
blockquote { border-left: 3px solid #b9c2cc; margin: 8px 0 8px 4px;
             padding: 2px 0 2px 12px; color: #444; background: #fafbfc; }
ul, ol { margin: 6px 0; padding-left: 26px; }
li { margin: 3px 0; }
hr { border: none; border-top: 1px solid #c8ccd2; margin: 16px 0; }
figure { margin: 12px 0; text-align: center; page-break-inside: avoid; }
figure img { max-width: 100%; border: 1px solid #cfd4da; }
figcaption { font-size: 9pt; color: #444; margin-top: 4px; text-align: center; }
a { color: #16437e; text-decoration: none; }
.pagebreak { page-break-before: always; }
"""


def embed_image(path):
    try:
        data = Path(path).read_bytes()
    except OSError:
        return None
    mime = MIME.get(Path(path).suffix.lower(), "application/octet-stream")
    return "data:%s;base64,%s" % (mime, base64.b64encode(data).decode("ascii"))


def inline(text, base_dir):
    """行内格式：`code`、**bold**、[text](url)、![alt](path)。"""
    text = _html.escape(text)

    codes = []

    def stash(m):
        codes.append(m.group(1))
        return "\x00CODE%d\x00" % (len(codes) - 1)

    text = re.sub(r"`([^`]+)`", stash, text)

    def img(m):
        data = embed_image(base_dir / m.group(2))
        alt = m.group(1)
        if data is None:
            return "<em>[图片缺失：%s]</em>" % _html.escape(m.group(2))
        return ('<figure><img src="%s" alt="%s"/>'
                '<figcaption>%s</figcaption></figure>') % (data, alt, alt)

    text = re.sub(r"!\[([^\]]*)\]\(([^)]+)\)", img, text)

    def link(m):
        label, url = m.group(1), m.group(2)
        if url.startswith(("http://", "https://")):
            return '<a href="%s">%s</a>' % (url, label)
        return "%s（%s）" % (label, url)

    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", link, text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)

    for i, c in enumerate(codes):
        text = text.replace("\x00CODE%d\x00" % i, "<code>%s</code>" % c)
    return text


IMG_LINE = re.compile(r"^!\[[^\]]*\]\([^)]+\)$")
UL_LINE = re.compile(r"^(\s*)[-*+]\s+(.*)$")
OL_LINE = re.compile(r"^(\s*)\d+[.)]\s+(.*)$")
LIST_LINE = re.compile(r"^(\s*)(?:[-*+]\s+|\d+[.)]\s+)")


def render_table(block, base_dir):
    def cells(row):
        row = row.strip()
        if row.startswith("|"):
            row = row[1:]
        if row.endswith("|"):
            row = row[:-1]
        return [c.strip() for c in row.split("|")]

    def align(sep):
        if sep.startswith(":") and sep.endswith(":"):
            return "center"
        if sep.endswith(":"):
            return "right"
        return "left"

    header = cells(block[0])
    aligns = [align(c) for c in cells(block[1])]
    out = ["<table>", "<tr>"]
    for h, a in zip(header, aligns):
        out.append('<th style="text-align:%s">%s</th>' % (a, inline(h, base_dir)))
    out.append("</tr>")
    for row in block[2:]:
        out.append("<tr>")
        for c, a in zip(cells(row), aligns):
            out.append('<td style="text-align:%s">%s</td>' % (a, inline(c, base_dir)))
        out.append("</tr>")
    out.append("</table>")
    return "\n".join(out)


def render_list(lines, base_dir):
    """连续列表行（含缩进续行）。按标记类型分组为 ul/ol。"""
    items = []
    for line in lines:
        um = UL_LINE.match(line)
        om = OL_LINE.match(line)
        if um or om:
            is_ul = um is not None
            text = (um or om).group(2)
            items.append([is_ul, text])
        elif line.strip() and items:
            items[-1][1] += " " + line.strip()
    out, prev = [], None
    for is_ul, text in items:
        tag = "ul" if is_ul else "ol"
        if tag != prev:
            if prev:
                out.append("</%s>" % prev)
            out.append("<%s>" % tag)
            prev = tag
        out.append("<li>%s</li>" % inline(text, base_dir))
    if prev:
        out.append("</%s>" % prev)
    return "\n".join(out)


def convert(md_text, base_dir):
    lines = md_text.split("\n")
    out, para = [], []
    in_code, code_buf = False, []

    def flush_para():
        if not para:
            return
        text = " ".join(para)
        para.clear()
        if IMG_LINE.match(text.strip()):
            out.append(inline(text, base_dir))
        else:
            out.append("<p>%s</p>" % inline(text, base_dir))

    i = 0
    while i < len(lines):
        line = lines[i]
        if in_code:
            if line.strip().startswith("```"):
                out.append("<pre><code>%s</code></pre>"
                           % _html.escape("\n".join(code_buf)))
                code_buf, in_code = [], False
            else:
                code_buf.append(line)
            i += 1
            continue
        s = line.strip()
        if s.startswith("```"):
            flush_para()
            in_code = True
        elif s == "<!--PAGEBREAK-->":
            flush_para()
            out.append('<div class="pagebreak"></div>')
        elif s.startswith("|"):
            block = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                block.append(lines[i])
                i += 1
            flush_para()
            out.append(render_table(block, base_dir))
            continue
        elif re.match(r"^(#{1,6})\s+\S", line):
            flush_para()
            m = re.match(r"^(#{1,6})\s+(.*)$", line)
            lvl = len(m.group(1))
            out.append("<h%d>%s</h%d>" % (lvl, inline(m.group(2), base_dir), lvl))
        elif re.match(r"^(-{3,}|\*{3,})$", s):
            flush_para()
            out.append("<hr/>")
        elif s.startswith(">"):
            flush_para()
            quote = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                quote.append(re.sub(r"^\s*>\s?", "", lines[i]))
                i += 1
            out.append("<blockquote>%s</blockquote>"
                       % inline(" ".join(quote), base_dir))
            continue
        elif LIST_LINE.match(line):
            flush_para()
            block = []
            while i < len(lines):
                l = lines[i]
                if LIST_LINE.match(l) or (l.strip() == "" and i + 1 < len(lines)
                                          and LIST_LINE.match(lines[i + 1])):
                    block.append(l)
                    i += 1
                elif l.strip() and l[:1] in (" ", "\t") and block:
                    block.append(l)
                    i += 1
                else:
                    break
            out.append(render_list(block, base_dir))
            continue
        elif s == "":
            flush_para()
        else:
            para.append(s)
        i += 1
    flush_para()
    if in_code:
        out.append("<pre><code>%s</code></pre>" % _html.escape("\n".join(code_buf)))
    return "\n".join(out)


def find_edge():
    for c in EDGE_CANDIDATES:
        if os.path.isfile(c):
            return c
    return shutil.which("msedge")


def run_edge(edge, html_path, pdf_path):
    url = "file:///" + str(html_path).replace("\\", "/")
    user_dir = tempfile.mkdtemp(prefix="edge_pdf_")
    try:
        base = [edge, "--headless=new", "--disable-gpu",
                "--user-data-dir=" + user_dir, "--virtual-time-budget=5000"]
        for extra in (["--no-pdf-header-footer"], []):
            if pdf_path.exists():
                pdf_path.unlink()
            cmd = base + extra + ["--print-to-pdf=" + str(pdf_path), url]
            r = subprocess.run(cmd, capture_output=True, timeout=120)
            if r.returncode == 0 and pdf_path.exists() \
                    and pdf_path.stat().st_size > 1000:
                return True
    finally:
        shutil.rmtree(user_dir, ignore_errors=True)
    return False


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    md = MD_PATH.read_text(encoding="utf-8")
    body = convert(md, HERE)
    doc = ("<!DOCTYPE html>\n<html lang=\"zh-CN\"><head>\n"
           "<meta charset=\"utf-8\"/>\n"
           "<title>IsomerEnumerator 课程大作业主文档</title>\n"
           "<style>%s</style>\n</head><body>\n%s\n</body></html>\n"
           % (CSS, body))
    HTML_PATH.write_text(doc, encoding="utf-8")
    print("[OK] %s (%d bytes)" % (HTML_PATH.name, HTML_PATH.stat().st_size))

    if "--html-only" in sys.argv:
        return

    edge = find_edge()
    if not edge:
        print("[ERROR] 未找到 msedge.exe，请手动用浏览器打开 report.html 打印为 PDF")
        sys.exit(2)
    if not run_edge(edge, HTML_PATH, PDF_PATH):
        print("[ERROR] Edge --print-to-pdf 失败")
        sys.exit(2)
    size = PDF_PATH.stat().st_size
    with open(PDF_PATH, "rb") as f:
        head = f.read(8)
    if not head.startswith(b"%PDF-"):
        print("[ERROR] 输出不是合法 PDF")
        sys.exit(2)
    pages = "?"
    try:
        raw = PDF_PATH.read_bytes()
        n_pages = raw.count(b"/Type /Page") - raw.count(b"/Type /Pages")
        if n_pages > 0:
            pages = str(n_pages)
    except OSError:
        pass
    print("[OK] %s (%d bytes, 约 %s 页)" % (PDF_PATH.name, size, pages))


if __name__ == "__main__":
    main()
