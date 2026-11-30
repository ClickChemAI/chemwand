# ChemWand User Guide

ChemWand is an MCP tool that frees your hands from drawing chemical structures: describe the figure to Claude and get back an editable ChemDraw file.

## What ChemWand is

ChemWand is a free, open-source extension for Claude that draws publication-style chemistry figures and saves them as **CDXML**, ChemDraw's own editable format. You describe the figure in plain language; Claude turns it into structures and a layout; ChemWand draws it and opens it in ChemDraw, where you can keep editing.

What it can make:

- single structures, including generic (Markush) structures with R groups
- reaction schemes, one row or several, with conditions above and below the arrows
- long multi-step routes folded into rows
- substrate-scope tables with yields, ee and dr
- catalytic cycles and mechanism rings
- radial figures (one starting material, many products)

It also answers a few everyday lab questions: molecular formula and exact mass, how much of each reagent to weigh, an SI-style experimental paragraph, and whether a retrosynthetic disconnection accounts for every atom.

**Every structure is checked before the file is written.** ChemWand reads each drawn structure back and compares it with the molecule that was asked for (an InChI round-trip). A structure that does not match is reported, not silently drawn wrong.

**It runs on your own computer.** There is no account, no API key and no server. Your figures stay on your machine. The only network call is the optional look-up of a compound by its published name on PubChem.

## What you need

| Item | Notes |
| --- | --- |
| Claude desktop app | Download from [claude.com/download](https://claude.com/download) and sign in. The web and phone apps cannot run ChemWand. |
| ChemDraw | To open and edit the figures. Without it the `.cdxml` files are still written. |
| Mac or Windows | Developed and tested on macOS. Windows has its own code paths but little testing so far. |
| Python | **Not needed** for options A and B: Claude installs it for you. Option C needs Python 3.11–3.14. |

Which install option to use depends on your Claude account:

- **Personal account** → option A, the one-click installer.
- **Organization account** (company or university, e.g. Scripps) → option B. Organizations usually block extensions, so the Install button of option A is greyed out.
- **Comfortable with a terminal** → option C works with any account.

## Install, option A: one-click (personal accounts)

About 2 minutes. Claude downloads Python and the chemistry libraries by itself.

1. Download **[chemwand.mcpb](https://github.com/ClickChemAI/chemwand/releases/latest/download/chemwand.mcpb)**.
2. Double-click the downloaded file. Claude Desktop opens an install page for ChemWand. (If nothing happens, open Claude Desktop → Settings → Extensions and drag the file in.)
3. Click **Install**. Claude shows its standard warning that an extension can access your computer and that Anthropic has not verified the developer. ChemWand is open source, so anyone can read what it does.
4. Wait while the first install downloads Python and the libraries (a few hundred MB, one to two minutes).
5. Open a new chat and type: *Use ChemWand to draw ibuprofen.*

With this option ChemWand works in **regular chats**.

**The Install button is grey?** Your account belongs to an organization that only allows approved extensions. Ask your IT to approve ChemWand, or use option B.

## Install, option B: through the Code tab (organization accounts)

About 5–10 minutes. Use this when your organization blocks extensions. You still do not need to install Python yourself.

1. **Download.** Open [github.com/ClickChemAI/chemwand](https://github.com/ClickChemAI/chemwand), click the green **Code** button, then **Download ZIP**. Unzip it and put the `chemwand-main` folder somewhere permanent, such as Documents. Do not move or rename it afterwards.
2. **Open it in Claude.** Open the Claude desktop app, switch to the **Code** tab, click the project-folder button and choose `chemwand-main`.
3. **Let Claude install it.** Paste the message below and send it. Click **Allow** whenever Claude asks to run a command. When it is done, Claude should report that 16 tools load.
4. **Restart Claude.** Fully quit and reopen it; closing the window is not enough. Mac: press Cmd+Q. Windows: right-click the Claude icon in the system tray (bottom right) and choose Quit.
5. **Try it.** In the **Code** tab, type: *Use ChemWand to draw ibuprofen.*

The message to paste in step 3:

```
Install ChemWand from this folder as a local MCP server, following the README. If Python 3.11 or newer is missing, install it in my user folder with uv. If this is Windows, register it with PYTHONUTF8=1.
```

With this option ChemWand works in the **Code tab only**, not in regular chats. If Claude says your organization does not allow it, your IT will need to approve it.

## Install, option C: by hand

For people comfortable with a terminal. Needs Python 3.11–3.14 (tested on 3.13).

```bash
git clone https://github.com/ClickChemAI/chemwand.git
cd chemwand
python3 -m venv venv
venv/bin/pip install -r requirements.txt
```

On Windows use `venv\Scripts\pip` and `venv\Scripts\python.exe`. Check that it loads (expect `16 tools`):

```bash
venv/bin/python -c "import asyncio, chemwand_mcp as m; print(len(asyncio.run(m.mcp.list_tools())), 'tools')"
```

Then register it with Claude Code, using absolute paths:

```bash
# macOS
claude mcp add --scope user chemwand -- /path/to/chemwand/venv/bin/python /path/to/chemwand/chemwand_mcp.py

# Windows (PYTHONUTF8=1 is required)
claude mcp add --scope user -e PYTHONUTF8=1 chemwand -- C:\path\to\chemwand\venv\Scripts\python.exe C:\path\to\chemwand\chemwand_mcp.py
```

Optional environment variables:

| Variable | Default | What it does |
| --- | --- | --- |
| `CHEMWAND_FIG_DIR` | `~/chemwand_figures` | Folder where figures are saved |
| `CHEMDRAW_APP` | `ChemDraw 23.1.2.app` | macOS only: your ChemDraw application name, used only by the optional clean-up step |
| `CHEMDRAW_FONT` | Arial, found automatically | Path to an Arial `.ttf` if it is not found |

## Using it

Just say what you want, the way you would ask a colleague. Mentioning "ChemWand" helps Claude pick the right tool. You do not need to know any parameters: Claude fills them in.

1. **Ask.** For example: *Use ChemWand to draw the Suzuki coupling of 4-bromoanisole with phenylboronic acid, Pd(PPh3)4, K2CO3, toluene/H2O, 90 °C, giving 4-methoxybiphenyl in 92% yield.*
2. **Claude draws it.** The file opens in ChemDraw automatically. Claude also tells you whether every structure passed the read-back check, and anything it could not do.
3. **Edit in ChemDraw.** The file is ordinary CDXML: move things, change fonts, add arrows, copy into your manuscript.
4. **Ask for changes in words** (*make the arrow longer*, *put the conditions below the arrow*, *abbreviate the protecting groups*), or edit by hand in ChemDraw. Ask Claude to save each new version under a new file name.

Where the files go: a `chemwand_figures` folder in your home folder.

| System | Folder |
| --- | --- |
| Mac | `~/chemwand_figures` |
| Windows | `C:\Users\<your name>\chemwand_figures` |

Why a new file name each time: if ChemDraw already has a file of the same name open, it may keep showing the old window, so you would be looking at the previous version.

## The 16 tools

Claude chooses the tool from your request; the names are only for reference.

| Tool | What it makes | A request to try |
| --- | --- | --- |
| `draw_molecule` | One structure, including R-group (Markush) structures, colour highlights and abbreviations | *Draw ibuprofen.* |
| `draw_linear_scheme` | Reaction schemes, one row or several, with conditions above and below the arrows | *Draw the Suzuki coupling of 4-bromoanisole and phenylboronic acid, Pd(PPh3)4, K2CO3, 90 °C, 92%.* |
| `draw_snaking_scheme` | A long route folded into rows of equal width | *Draw this 7-step route as a snake, three steps per row: …* |
| `draw_scope_table` | Substrate-scope table: a general reaction on top, a grid of products with yields, ee, dr and footnotes | *Make a scope table for this reaction: R = Me 85%, Et 80%, iPr 72%, Ph 90%.* |
| `draw_catalytic_cycle` | Catalytic cycles and mechanism rings, with species on a circle | *Draw the catalytic cycle of a Buchwald–Hartwig amination.* |
| `draw_radial_figure` | One starting material in the centre, products around it | *Put 4-bromoanisole in the centre with Suzuki, Heck, Sonogashira and Buchwald products around it.* |
| `merge_figures` | Several figures you already drew, combined into one file | *Merge scheme1 and scheme2 into one file, one above the other.* |
| `stereo_ingest` | Reads the stereocentres ChemDraw perceives from your wedges (paste SMILES copied with Edit > Copy As > SMILES) | *Here are the SMILES from my scheme; which stereocentres are defined?* |
| `stereo_lint` | Flags structures with undefined stereocentres | *Check this scheme for undefined stereocentres.* |
| `stereo_propagate` | Carries stereochemistry from a reference structure across a scheme; never guesses new centres | *Use compound 1's stereochemistry for compounds 2–5.* |
| `stereo_gallery` | Every structure drawn with wedges in one file, to compare against your own drawing | *Draw all compounds of this route with wedges so I can compare.* |
| `molecular_properties` | Formula, MW, exact mass, tPSA, logP (Crippen estimate), H-bond donors and acceptors | *Give me the formula and exact mass of these three products.* |
| `lookup_structure` | The structure of a named compound from PubChem (published names and CAS numbers only) | *Look up the structure of vancomycin and draw it.* |
| `reaction_amounts` | How much of each reagent to weigh out at a given scale | *How much of each reagent do I need for this step at 0.5 mmol?* |
| `check_disconnection` | Whether every atom of a target comes from the proposed precursors in one retrosynthetic step | *Check this disconnection: target …, precursors …* |
| `write_procedure` | An experimental paragraph for one step, in ACS supporting-information style, with all amounts calculated | *Write the SI procedure for this step at 1.0 mmol.* |

## Tips for good results

- **Named compounds: ask for a PubChem look-up.** Say *look up DIAD and draw it* rather than letting Claude write the structure from memory. A remembered structure can be wrong and still pass the read-back check, because that check compares the drawing with the structure Claude gave, not with the real compound. Only published names and CAS numbers are sent to PubChem; never send internal compound codes.
- **Generic structures.** Ask for R groups directly (*draw the aryl bromide with R1 on the ring and R2 on the nitrogen*); they are drawn as labelled R1, R2 nodes. You can rename them, for example to Ar or X.
- **Abbreviations.** Say *abbreviate the protecting groups*. 41 common groups are supported, among them Boc, Cbz, Fmoc, Troc, Alloc, Bn, Ph, OAc, OMe, OBn, OTBS, OTIPS, OTBDPS, OTMS, OMOM, OPMB, OSEM, OTHP, NHBoc, CF3 and NO2. Other groups are drawn in full.
- **Stereochemistry.** If the paper prints descriptors such as (1R,2S), give them: in reaction schemes, ChemWand checks your structures against them and reports a mismatch. For a racemic product with a known relative configuration, say so (*racemic, relative configuration as drawn*).
- **Journal widths.** Ask for a figure that fits an ACS single column (3.33 in) or double column (7 in); the default page is US Letter.
- **Highlights.** Ask for a coloured reaction site, or a bold, hashed, dashed or wavy bond (*highlight the C–Br bond in red*).
- **Amounts.** Let `reaction_amounts` or `write_procedure` do the arithmetic. For liquids give the density, for solutions the molarity; if something is missing, Claude asks instead of guessing.
- **One change at a time.** Small requests (*move the yield below the product*) give more predictable results than rewriting the whole request.

## Troubleshooting

| Problem | What to do |
| --- | --- |
| The Install button is grey | Your organization only allows approved extensions. Ask IT to approve ChemWand, or use option B. |
| Install fails with a Python or dependency error | Update Claude Desktop to the latest version and try again. If it still fails, report the full error in [Issues](https://github.com/ClickChemAI/chemwand/issues). |
| Claude says it has no ChemWand tools | Fully quit Claude and reopen it. With option A, check Settings → Extensions that ChemWand is enabled. With option B, draw from the Code tab. |
| Option B stops with an error | Paste the error back to Claude and ask it to fix it. If Claude says your organization does not allow it, IT needs to approve it. |
| ChemDraw shows an old version of the figure | Ask for a new file name; ChemDraw keeps showing a window it already has open under the same name. |
| The file was written but did not open | Open it from the `chemwand_figures` folder. On a Mac, check that `.cdxml` files open with ChemDraw by default. |
| A structure is reported as not matching | Read what Claude reports. Usually the structure it wrote was wrong; ask it to look the compound up on PubChem and redraw. |
| A group is drawn in full instead of abbreviated | It is not among the 41 supported abbreviations. |
| Text widths look slightly off after option C | The `uharfbuzz` package is missing; install it with pip. |

## Limits, license and links

- **Layout style.** Figures follow the ACS 1996 drawing settings (14.4 pt bonds, 10 pt Arial).
- **Abbreviations.** 41 hand-written groups only; others are drawn in full.
- **Windows.** Supported but little tested; please report problems.
- **Not included.** Reading structures from images or PDFs, and NMR prediction, are not part of this release.
- **License.** MIT: free to use, modify and share, including commercially, as long as the copyright notice is kept.
- **Trademark.** ChemDraw is a trademark of Revvity, Inc. ChemWand is an independent project, not affiliated with Revvity; it writes CDXML files and does not include or modify ChemDraw.

Links:

- Code and README: [github.com/ClickChemAI/chemwand](https://github.com/ClickChemAI/chemwand)
- One-click installer: [chemwand.mcpb](https://github.com/ClickChemAI/chemwand/releases/latest/download/chemwand.mcpb)
- Questions and bug reports: [Issues](https://github.com/ClickChemAI/chemwand/issues)
