"""Rebuild 'Deployment Lab.html' from src/ (python deploy_lab/build.py).
Default: one offline file with three.js inlined from vendor/. --cdn: load three.js from cdnjs/jsdelivr instead."""
import pathlib, sys
d = pathlib.Path(__file__).resolve().parent
head = (d / "src/app/head.html").read_text(); body = (d / "src/app/body.html").read_text()
eng = (d / "src/engine.js").read_text()
app = "\n".join((d / f"src/app/app{i}.js").read_text() for i in range(1, 8))
if "--cdn" in sys.argv:
    libs = ('<script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>\n'
            '<script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>')
else:
    libs = f'<script>{(d / "vendor/three.min.js").read_text()}</script>\n<script>{(d / "vendor/OrbitControls.js").read_text()}</script>'
html = (head + "\n" + body + "\n" + libs + f'\n<script id="engine-src">\n{eng}\n</script>\n<script>\n{app}\n</script>\n')
html = ("<!doctype html><html><head><meta charset='utf-8'><meta name='viewport' content='width=device-width, initial-scale=1, viewport-fit=cover'>\n"
        + html.replace("</style>", "</style></head><body>", 1) + "</body></html>")
out = d / ("Deployment Lab (cdn).html" if "--cdn" in sys.argv else "Deployment Lab.html")
out.write_text(html)
print("wrote", out, len(html) // 1024, "KB")
