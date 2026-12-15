# Build the manual

All pages are ordinary Markdown. Start with [the manual index](index.md) in a repository viewer. Relative links work in the source tree. The compiled site adds navigation, a table of contents and search on a web host.

## Compile locally

Run from the checkout root with Python 3.11 or later. This build needs only the documentation dependencies. The simulation runtime, data, notebooks and GUI are optional.

```bash
python3 -m venv .venv/docs
.venv/docs/bin/python -m pip install -r requirements-docs.txt
.venv/docs/bin/python -m mkdocs build --strict
```

Open `build/manual/index.html` directly or copy the entire `build/manual` directory to a static host. Keep the page files and their asset directories together. For a portable archive, run the following command.

```bash
.venv/docs/bin/python -m zipfile -c build/electronflash-manual.zip build/manual
```

Extract the archive before reading it offline. Use the sidebar and the browser's Find command when local file access limits search. External repository links require a connection. Local study outputs appear as paths under `runs/` and stay outside the site.

## Online viewers

- GitHub and other Markdown viewers can open the Markdown files directly.
- Read the Docs can build this checkout using `.readthedocs.yaml`, `mkdocs.yml` and `requirements-docs.txt`. A maintainer can connect the repository and select the branch to publish.
- The [run diagram source](assets/run.mmd) is plain Mermaid. Paste its contents into the [Mermaid Live Editor](https://mermaid.live/) or another compatible renderer. The [static SVG](assets/run.svg) displays offline without executing JavaScript.

## Maintain the manual

Add new pages to the navigation in `mkdocs.yml`. Link to local pages with their relative `.md` paths. Use repository links for tracked notebooks and scripts outside the manual. Keep generated data, patient images and workstation-specific paths out of the documentation assets.

When changing the diagram, update both its source and the checked-in SVG. The optional command below uses Node.js and the specified renderer from a temporary package directory. The regular manual build uses the existing SVG.

```bash
npm install --prefix build/diagrams --ignore-scripts beautiful-mermaid@1.1.3
node scripts/render_manual_diagram.mjs
```

To exercise the desktop regression test on a Linux machine with Xvfb and
the project dependencies installed, run the following command at the checkout root.

```bash
EFSIM_GUI_INTEGRATION=1 MPLBACKEND=Agg xvfb-run -a python -m unittest discover -s tests -p test_desktop_integration.py -v
```

The documentation CI job builds with strict link and anchor checks on every push and pull request. Publishing is separate.
