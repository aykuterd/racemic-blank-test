"""makale_A.md -> makale_A.html -> makale_A.pdf (Chrome headless, MathJax).

Kullanım: python makale_A/pdf_yap.py [makale_A_jcim]   (markdown + pymdown-extensions gerekir)
"""
import re
import subprocess
import sys
from pathlib import Path

import markdown
import yaml

D = Path(__file__).resolve().parent
AD = sys.argv[1] if len(sys.argv) > 1 else "makale_A"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

metin = (D / f"{AD}.md").read_text()
assert "{{" not in metin, "doldurulmamış yer var"
_, bas, govde = metin.split("---\n", 2)
m = yaml.safe_load(bas)

# Kaynaklar ilk atıf sırasına göre numaralansın (python-markdown tanım sırasını kullanıyor)
tanim = dict(re.findall(r"^\[\^(\w+)\]:(.*)$", govde, re.M))
govde = re.sub(r"^\[\^\w+\]:.*\n?", "", govde, flags=re.M)
sira = list(dict.fromkeys(re.findall(r"\[\^(\w+)\]", govde)))
assert set(sira) == set(tanim), set(sira) ^ set(tanim)
govde += "\n" + "".join(f"[^{k}]:{tanim[k]}\n" for k in sira)

assert "@@" not in metin, "doldurulmamış yer var: " + str(re.findall(r"@@\w+@@", metin))
html = markdown.markdown(
    govde,
    extensions=["footnotes", "tables", "pymdownx.arithmatex"],
    extension_configs={"pymdownx.arithmatex": {"generic": True}},
)
# ![alt](src) -> numaralı şekil + altyazı
html = re.sub(
    r'<p><img alt="([^"]*)" src="([^"]*)"\s*/?></p>',
    lambda g: f'<figure><img src="{g[2]}"><figcaption>{g[1]}</figcaption></figure>',
    html,
)

# Yan yana atıflar: 9,10,11 -> 9–11
SUP = r'<sup id="fnref\d*:\w+"><a class="footnote-ref" href="#fn:\w+">\d+</a></sup>'
def birlestir(g):
    n = sorted(int(x) for x in re.findall(r">(\d+)</a>", g[0]))
    ardisik = len(n) > 2 and n[-1] - n[0] == len(n) - 1
    return f"<sup>{n[0]}–{n[-1]}</sup>" if ardisik else f"<sup>{','.join(map(str, n))}</sup>"
html = re.sub(f"(?:{SUP}){{2,}}", birlestir, html)
# Unicode üst simgeler Times'ta farklı yazı tiplerine düşüyor (10⁻¹⁷ bozuk görünüyor) -> <sup>
UST = "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺"
html = re.sub(f"[{UST}]+", lambda g: f"<sup>{g[0].translate(str.maketrans(UST, '0123456789−+'))}</sup>", html)

sayfa = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>{m['title']}</title>
<script>window.MathJax={{tex:{{inlineMath:[['\\\\(','\\\\)']],displayMath:[['\\\\[','\\\\]']]}}}};</script>
<script src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js"></script>
<style>
@page {{ size: A4; margin: 22mm 20mm; }}
body {{ font-family: "Times New Roman", Times, serif; font-size: 11pt; line-height: 1.45; color: #191919; }}
h1 {{ font-size: 17pt; text-align: center; margin: 0 0 6pt; }}
.yazar, .tarih {{ text-align: center; margin: 2pt 0; }}
.tarih {{ color: #666; font-size: 10pt; margin-bottom: 14pt; }}
h2 {{ font-size: 13pt; margin: 16pt 0 6pt; }}
h3 {{ font-size: 11.5pt; font-style: italic; margin: 12pt 0 4pt; }}
h2, h3 {{ break-after: avoid; page-break-after: avoid; }}
sup, sub {{ font-size: 70%; line-height: 0; }}
p {{ text-align: justify; margin: 0 0 7pt; }}
figure {{ margin: 10pt 0; page-break-inside: avoid; text-align: center; }}
figure img {{ max-width: 100%; max-height: 105mm; }}
figcaption {{ font-size: 9.5pt; text-align: justify; margin-top: 4pt; }}
.footnote {{ font-size: 9.5pt; }}
.footnote hr, .footnote-backref {{ display: none; }}
code {{ font-size: 9.5pt; }}
table {{ border-collapse: collapse; font-size: 8.5pt; margin: 8pt auto; page-break-inside: avoid; }}
th, td {{ border-bottom: 0.5pt solid #999; padding: 2pt 5pt; text-align: left; vertical-align: top; }}
th {{ border-bottom: 1pt solid #191919; }}
</style></head><body>
<h1>{m['title']}</h1><p class="yazar">{m['author']}</p><p class="tarih">{m['date']}</p>
{html}
</body></html>"""

# ACS: TOC grafiği kaynakçadan sonra, ayrı son sayfada
if m.get("toc"):
    sayfa = sayfa.replace("</body>", f'<div style="break-before: page; text-align: center"><h2>{m.get("toc_baslik", "For Table of Contents Only")}</h2><img src="{m["toc"]}" style="width: {m.get("toc_genislik", "3.25in")}"><p>{m.get("toc_metin", "")}</p></div></body>')

h = D / f"{AD}.html"
h.write_text(sayfa)
pdf = D / f"{AD}.pdf"
subprocess.run(
    [CHROME, "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
     "--virtual-time-budget=20000", f"--print-to-pdf={pdf}", h.as_uri()],
    check=True, capture_output=True,
)
print(pdf, pdf.stat().st_size, "bayt")
sys.exit(0)
