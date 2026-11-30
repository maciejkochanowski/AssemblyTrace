"""Assemble the static site for GitHub Pages: the page in web/, the AssemblyTrace wheel, examples/ and the user guide.

    python -m pip install build markdown
    python -m build --wheel --outdir dist
    python web/build_site.py --wheel dist/assemblytrace-*.whl --out _site

The page reads wheel.json to find the wheel, so it works for any version, and
examples/index.json to find the example files (a static host lists no folders).
The user guide, docs/guide/GUIDE.md with its images in docs/guide/img/, becomes
guide/index.html; its links to other files of the repository point to GitHub.
"""
import argparse
import glob
import hashlib
import html
import json
import posixpath
import re
import shutil
import sys
import zipfile
from pathlib import Path

WEB = Path(__file__).resolve().parent
ROOT = WEB.parent
PAGE_FILES = ('index.html', 'style.css', 'app.js', 'worker.js', 'engine.js', 'runner.py', 'favicon.svg')
FONTS = WEB / 'fonts'          # Newsreader and IBM Plex (SIL OFL), served from the site itself
GUIDE = ROOT / 'docs' / 'guide'
GUIDE_REL = 'docs/guide'
REPO_URL = 'https://github.com/maciejkochanowski/AssemblyTrace'
SITE_URL = 'https://maciejkochanowski.github.io/AssemblyTrace/'
# the guide has no scripts and loads only its own stylesheets, fonts and images
GUIDE_CSP = "default-src 'none'; style-src 'self'; font-src 'self'; img-src 'self'; base-uri 'none'; form-action 'none'"
# the mark of the site header: three versions in a row, the last one the release
MARK = ('<svg viewBox="0 0 32 32" aria-hidden="true"><path d="M5 16h22" stroke="currentColor" stroke-width="1.5"/>'
        '<circle cx="6" cy="16" r="3.2" fill="currentColor"/><circle cx="16" cy="16" r="3.2" fill="currentColor"/>'
        '<circle cx="26" cy="16" r="3.2" fill="currentColor"/>'
        '<circle cx="26" cy="16" r="6.5" fill="none" stroke="currentColor" stroke-width="1.5"/></svg>')


def wheel_version(wheel: Path) -> str:
    with zipfile.ZipFile(wheel) as z:
        meta = next(n for n in z.namelist() if n.endswith('.dist-info/METADATA'))
        for line in z.read(meta).decode('utf-8').splitlines():
            if line.startswith('Version:'):
                return line.split(':', 1)[1].strip()
    raise ValueError(f'{wheel}: no Version in METADATA')


def github_slug(value: str, separator: str = '-') -> str:
    """Heading ids as GitHub makes them, so the guide's links to its own sections work in both places."""
    return re.sub(r'[^\w\- ]', '', value.strip().lower()).replace(' ', separator)


def site_href(href: str) -> str:
    """Where a link of GUIDE.md points from guide/index.html on the site."""
    if href.startswith(SITE_URL):                 # the browser app and the guide itself
        return '../' + href[len(SITE_URL):]
    if href.startswith('#') or re.match(r'^[a-zA-Z][a-zA-Z0-9+.-]*:', href):
        return href
    path, _, fragment = href.partition('#')
    target = posixpath.normpath(posixpath.join(GUIDE_REL, path))
    if target.startswith('..') or not (ROOT / target).exists():
        raise ValueError(f'GUIDE.md links to {href}, which is not in the repository')
    if target.startswith(GUIDE_REL + '/img/'):
        return href
    kind = 'tree' if (ROOT / target).is_dir() else 'blob'
    return f'{REPO_URL}/{kind}/main/{target}' + (f'#{fragment}' if fragment else '')


def render_guide(text: str) -> tuple:
    """GUIDE.md as an HTML fragment for the site, and the guide's title. Checks images and links."""
    try:
        import markdown
    except ImportError:
        raise SystemExit('build_site.py: the user guide needs the markdown package: python -m pip install markdown')
    body = markdown.markdown(text, extensions=['tables', 'fenced_code', 'toc'],
                             extension_configs={'toc': {'slugify': github_slug}}, output_format='html')
    ids = re.findall(r'\sid="([^"]+)"', body)
    if len(ids) != len(set(ids)):
        raise ValueError('GUIDE.md has two headings with the same id')
    for src in re.findall(r'<img[^>]*\ssrc="([^"]*)"', body):
        if not src.startswith('img/') or not (GUIDE / html.unescape(src)).is_file():
            raise ValueError(f'GUIDE.md shows an image that is not in docs/guide/img: {src}')

    def link(m):
        href = html.unescape(m.group(1))
        if href.startswith('#') and href[1:] not in ids:
            raise ValueError(f'GUIDE.md links to a section that does not exist: {href}')
        return f'href="{html.escape(site_href(href), quote=True)}"'
    body = re.sub(r'href="([^"]*)"', link, body)
    if re.search(r'\sstyle="|<script|<iframe', body):
        raise ValueError('GUIDE.md produced inline styles or scripts, which the guide page does not allow')
    body = body.replace('<img ', '<img loading="lazy" decoding="async" ')
    body = re.sub(r'<p>(<img [^>]*>)</p>', r'<p class="figure">\1</p>', body)
    body = body.replace('<table>', '<div class="guide-table"><table>').replace('</table>', '</table></div>')
    body = re.sub(r'<p><em>(Figure \d+\.)\s*(.*?)</em></p>', r'<p class="caption"><b>\1</b> \2</p>', body, flags=re.S)
    title = re.search(r'<h1[^>]*>(.*?)</h1>', body, flags=re.S)
    return body, re.sub(r'<[^>]+>', '', title.group(1)) if title else 'User guide'


def split_guide(body: str) -> tuple:
    """The guide's title and first paragraph go into the page header; returns (lede, rest, contents)."""
    m = re.match(r'\s*<h1[^>]*>.*?</h1>\s*<p>(.*?)</p>', body, flags=re.S)
    if not m:
        raise ValueError('GUIDE.md must start with its title and an introductory paragraph')
    rest = body[m.end():]
    contents = [(i, re.sub(r'<[^>]+>', '', t)) for i, t in re.findall(r'<h2 id="([^"]+)">(.*?)</h2>', rest, flags=re.S)
                if i != 'contents']
    return m.group(1), rest, contents


GUIDE_PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="{csp}">
<meta name="referrer" content="no-referrer">
<meta name="color-scheme" content="light dark">
<meta name="description" content="How to use AssemblyTrace in the browser, on the command line and from Python, and how to read its report.">
<title>{title}</title>
<link rel="icon" href="../favicon.svg" type="image/svg+xml">
<link rel="preload" href="../fonts/newsreader-latin-opsz-normal.woff2" as="font" type="font/woff2" crossorigin>
<link rel="preload" href="../fonts/ibm-plex-sans-latin-400-normal.woff2" as="font" type="font/woff2" crossorigin>
<link rel="stylesheet" href="../style.css">
<link rel="stylesheet" href="guide.css">
</head>
<body>
<a class="skip" href="#main">Skip to the guide</a>

<header class="field">
  <div class="wrap">
    <div class="bar">
      <a class="wordmark" href="../">{mark}AssemblyTrace</a>
      <nav class="topnav" aria-label="Site">
        <a href="../">Run AssemblyTrace in your browser</a>
        <a href="./" aria-current="page">User guide</a>
        <a href="{repo}">Source code on GitHub</a>
      </nav>
    </div>
    <div class="guide-hero">
      <h1>{title}</h1>
      <p class="lede">{lede}</p>
      <p class="byline">Maciej Kochanowski and Joanna D&#261;browska, National Veterinary Research Institute,
        Pu&#322;awy, Poland. For AssemblyTrace {version}.</p>
    </div>
  </div>
</header>

<div class="wrap guide-layout">
  <nav class="toc" aria-labelledby="toc-h">
    <p class="toc-title" id="toc-h">Contents</p>
    <ol>
{contents}
    </ol>
  </nav>
  <main id="main" class="guide">
{body}
  </main>
</div>

<footer class="field">
  <div class="wrap">
    <div class="foot">
      <div>
        <h2>How to cite</h2>
        <p><cite>Kochanowski, M., &amp; D&#261;browska, J. AssemblyTrace [software]. Zenodo.</cite>
          <a href="https://doi.org/10.5281/zenodo.24668118">doi:10.5281/zenodo.24668118</a></p>
        <p>This DOI covers all versions; the Zenodo page gives the DOI of each release.</p>
      </div>
      <div>
        <h2>Resources</h2>
        <ul>
          <li><a href="../">Run AssemblyTrace in your browser</a></li>
          <li><a href="{repo}/blob/main/docs/guide/GUIDE.md">This guide on GitHub</a></li>
          <li><a href="https://pypi.org/project/assemblytrace/">Python package</a>: <code>pip install assemblytrace</code></li>
          <li><a href="https://bio.tools/assemblytrace">Entry in bio.tools</a></li>
        </ul>
      </div>
      <div>
        <h2>Acknowledgement</h2>
        <p>AssemblyTrace is in part an outcome of genome assembly work on Anisakidae carried out in the research
          action MINIATURA 6 of the National Science Centre, Poland (2022/06/X/NZ6/00427), at the National Veterinary
          Research Institute, Pu&#322;awy, Poland.</p>
      </div>
    </div>
    <div class="colophon">
      <p>User guide for AssemblyTrace {version}, released with it under the
        <a href="{repo}/blob/main/LICENSE">MIT licence</a>. Typefaces: Newsreader and IBM Plex, under the SIL Open
        Font License.</p>
    </div>
  </div>
</footer>
</body>
</html>
"""


def build_guide(out: Path, version: str) -> int:
    """Write guide/index.html, guide/guide.css and guide/img/. Returns the number of images."""
    body, title = render_guide((GUIDE / 'GUIDE.md').read_text(encoding='utf-8'))
    lede, body, contents = split_guide(body)
    dest = out / 'guide'
    (dest / 'img').mkdir(parents=True)
    toc = '\n'.join(f'      <li><a href="#{html.escape(i, quote=True)}">{html.escape(t)}</a></li>' for i, t in contents)
    page = GUIDE_PAGE.format(csp=GUIDE_CSP, title=html.escape(title), repo=REPO_URL, mark=MARK, lede=lede,
                             contents=toc, version=html.escape(version), body=body)
    (dest / 'index.html').write_text(page, encoding='utf-8')
    shutil.copy2(WEB / 'guide.css', dest / 'guide.css')
    images = sorted(f for f in (GUIDE / 'img').iterdir() if f.is_file() and not f.name.startswith('.'))
    for f in images:
        shutil.copy2(f, dest / 'img' / f.name)
    return len(images)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--wheel', required=True, help='the built assemblytrace wheel (a glob is accepted)')
    p.add_argument('--out', required=True, help='site directory to (re)create')
    p.add_argument('--examples', default=str(ROOT / 'examples'), help='example project to bundle')
    args = p.parse_args(argv)

    wheels = sorted(glob.glob(args.wheel)) or [args.wheel]
    if len(wheels) != 1 or not Path(wheels[0]).is_file() or not wheels[0].endswith('-py3-none-any.whl'):
        p.error(f'expected exactly one pure-Python wheel, got {wheels}')
    wheel = Path(wheels[0])

    out = Path(args.out)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for name in PAGE_FILES:
        shutil.copy2(WEB / name, out / name)
    (out / 'fonts').mkdir()
    for f in sorted(FONTS.iterdir()):
        if f.suffix in ('.woff2', '.txt'):
            shutil.copy2(f, out / 'fonts' / f.name)
    shutil.copy2(wheel, out / wheel.name)
    data = wheel.read_bytes()
    manifest = {'wheel': wheel.name, 'version': wheel_version(wheel),
                'sha256': hashlib.sha256(data).hexdigest(), 'bytes': len(data)}
    (out / 'wheel.json').write_text(json.dumps(manifest, indent=1) + '\n', encoding='utf-8')

    examples = sorted(f for f in Path(args.examples).iterdir() if f.is_file() and not f.name.startswith('.'))
    (out / 'examples').mkdir()
    for f in examples:
        shutil.copy2(f, out / 'examples' / f.name)
    (out / 'examples' / 'index.json').write_text(
        json.dumps({'files': [f.name for f in examples]}, indent=1) + '\n', encoding='utf-8')
    images = build_guide(out, manifest['version'])
    (out / '.nojekyll').write_text('', encoding='utf-8')     # serve files as they are
    print(f'site in {out}: AssemblyTrace {manifest["version"]} ({wheel.name}), {len(examples)} example files, '
          f'user guide with {images} images')
    return 0


if __name__ == '__main__':
    sys.exit(main())
