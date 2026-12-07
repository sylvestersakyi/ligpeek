# <img src="src/ligpeek/assets/ligpeek.svg" width="38" height="38" alt=""> LigPeek

LigPeek gives you a 2D view of which receptor residues your ligand contacts during a molecular dynamics (MD) simulation. Press **Play** or drag the timeline to see when contacts form and disappear. You can then jump to a frame of interest and see exactly what to look for in the 3D trajectory.

[**Try the demo**](https://sylvestersakyi.github.io/ligpeek/) · [**Analyze your own trajectory**](https://github.com/sylvestersakyi/ligpeek#open-your-own-trajectory)

## Open your own trajectory

### Install with a coding agent

Paste this prompt into a coding agent that can run commands on your computer, such as Codex, Claude Code, Google Antigravity, or GitHub Copilot CLI.

```text
Install LigPeek from https://github.com/sylvestersakyi/ligpeek on my computer.
Follow the README and use a fresh Python 3.12 virtual environment.
Check that `ligpeek --help` works, then run `ligpeek open` and give me
the local URL so I can open the viewer and load my trajectory.
```

### Install manually

Clone the repository and install into a fresh environment. The installation has been tested with Python 3.12 on Apple Silicon and Linux x86-64.

```sh
git clone https://github.com/sylvestersakyi/ligpeek.git
cd ligpeek
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install .
ligpeek open
```

In the browser, choose the coordinate structure, production trajectory and a single-molecule ligand SDF. Add the separate topology if the simulation uses one. The structure, topology and trajectory must describe the same atoms in the same order. For a first pass, enter **10** in **Stop before**. Click **Build player**. Pick a ligand atom in the 2D drawing and use **Next contact change** or **Play** to follow its partners in both views.

The picker sends the files to a process listening on your own computer. Original inputs are read-only. The program keeps the finished player under `~/ligpeek-reports/`. You can choose another directory with `--workspace`. For large trajectories, run the `movie` command below on a compute node and copy the resulting player folder to your laptop. Reopen that folder with `ligpeek open --bundle tyk2-player`.

### Share a selected interval

In the local app, expand **Frames**, select source frames or time in ps, enter both endpoints and click **Apply**. **Export interval** downloads one HTML file with the selected coordinates, contact measurements, ligand diagram, methods, versions and notices. It opens with the selected receptor style and interaction filters. The recipient can open it offline without installing Python, switch styles, and restore hidden families. The report contains molecular coordinates and source filenames, so choose an interval and audience appropriate for your data.

You can make the same file from an existing player at the command line. Frame and time endpoints are inclusive. The time option uses the recorded frame times. For data without ordered physical times, choose source frame numbers.

```sh
ligpeek export --bundle tyk2-player --first-frame 0 --last-frame 99 --output first-100.html
ligpeek export --bundle tyk2-player --start-ps 2 --end-ps 200 --output first-200ps.html
```

### When a file needs attention

- **Multiple copies of the ligand.** Select the intended complete residue, for example `resindex 5`, and inspect its chain and residue identity. Chemically identical copies require you to choose the biological target.
- **Ambiguous atom identities.** Compare the SDF with the named ligand used to prepare the system. The **Confirmed atom map** field accepts a CSV with one-based `sdf_atom` and zero-based `topology_index`. If only equivalent hydrogen identities are unresolved, use a heavy-atom SDF whose bond orders, stereochemistry, protonation and heavy-atom numbering you have verified. Hydrogen contacts can still use explicit hydrogens bonded to identified atoms in the simulation.
- **Atom counts or names disagree.** Use the exact topology and structure used for the saved trajectory. A solvent-stripped trajectory needs matching stripped inputs with the same atom order. Binary trajectories typically cannot reveal a silent reordering of atoms.
- **Missing ligand chemistry.** Supply an SDF for the simulated molecule with defined elements and bond orders. A coordinate-only ligand PDB cannot establish that information. When input validation fails, the picker retains the selected files so you can correct the indicated field and retry.

## Make a player for your trajectory

Install the package with `python -m pip install .`. Run this command with the coordinate structure, trajectory and ligand SDF. Add `--topology system.psf` when the topology is a separate file. The SDF supplies the ligand chemistry and atom numbering.

```sh
ligpeek movie \
  --structure system.pdb --trajectory production.xtc --ligand-sdf jmc_28.sdf \
  --select "chainID X and resid 0 and resname L1" \
  --title "TYK2 / jmc_28" --output tyk2-player
```

Open `tyk2-player/index.html` in a browser with WebGL enabled for the 3D view. The browser checks for this release use Chrome on macOS. To open it through localhost, run `python -m http.server 8000 --bind 127.0.0.1 --directory tyk2-player` and visit `http://127.0.0.1:8000/`. Keep `index.html`, `assets/` and `chunks/` together when moving the player. The browser loads pocket data from this folder. All scientific analysis runs where you execute the Python command.

- **Play or scrub.** The player opens paused on the first exported frame. Use **Play**, the step buttons or the slider. Space and the arrow keys also work when the page has focus. Original frame indices and recorded times are preserved. Playback speed is in saved frames per second.
- **Follow one atom.** Click an atom in the ligand drawing or the 3D pocket, or choose its SDF number in **Ligand atom**. The timeline gives a row to each distinct partner, interaction rule and participating atom combination. Separate colored rows make simultaneous contacts and gaps visible. **Next contact change** jumps to the next sampled gain or loss for that atom.
- **Inspect the chemistry.** Click a contact line or an entry in **Contacts in this frame** to highlight both ends in 3D and inspect the measured geometry and ProLIF rule. Hydrogen bonds start at the participating heavy atom. Stacking lines start at the center of the participating ring. Each contact family has a distinct color and line style. Selecting an explicit hydrogen reveals it at its bonded parent in the fixed 2D drawing.
- **Filter interactions.** The four buttons under the ligand diagram control the contact families shown in both views, the current-frame list and the timeline. **Next contact change** follows the visible families for the selected atom. Changing a filter during playback keeps the trajectory moving.
- **Change the receptor.** Choose **Ball and stick**, **Backbone trace**, **Cartoon** or **Space-filling** above the black 3D viewport. The ligand and camera keep their positions. Cartoon colors helices in rose, strands in gold and loops in muted teal. MDTraj computes simplified DSSP from each analyzed frame of the receptor backbone. Local segments extend up to four peptide-connected residues on either side of pocket residues. A break in the backbone or its displayed periodic image breaks the trace. To enable Cartoon on a player from an earlier version, rebuild the player from its source trajectory.
- **Narrow the interval.** Expand **Frames**, enter inclusive saved source-frame endpoints, and select **Apply**. The timeline and occupancy percentages use that interval. Click a timeline band to seek. The **All atoms** timeline shows the fraction of frames with at least one contact in each family.

Use `--start 0 --stop 100` to build a short review. CLI ranges use an exclusive stop. To reuse verified measurements, add `--analysis contacts-jmc28` with the same input files. By default, the export covers the analyzed samples. A narrower range or larger stride can be exported from those samples. Reuse checks the ligand mapping, identities, source frame times, event membership and contact geometry. New contact analyses also record the SHA-256 digests of the original inputs.

The 2D pocket contours and residue positions are schematic and fixed for the exported interval. They are arranged using the ligand drawing, contact anchors and the first pocket pose. The 3D view includes all contacting residues in the export plus residues within 5 Å of the ligand on its first frame. It uses measured coordinates, reconstructed under periodic boundaries and rigidly oriented for viewing. Mol* renders the atoms, bonds and contact geometry, including an additional periodic image when a contact requires it. Pocket coordinates and frame measurements load in chunks of 64 saved samples. A compact index of contact runs supports timeline navigation without loading the full trajectory into the browser.

## Review the ligand atom map

Install the package in a scientific Python environment with `python -m pip install .`. From a checkout with the dependencies installed, the headless entry point is:

```sh
PYTHONPATH=src python -m ligpeek review \
  --structure system.pdb --trajectory production.xtc --ligand-sdf jmc_28.sdf \
  --select "chainID X and resid 0 and resname L1" --output review-jmc28
```

Add `--topology system.psf` for a separate topology. Supply the same atom order in the coordinate structure, topology and trajectory. With labeled structure files the reader checks the names and residue order against a separate topology. Binary coordinate trajectories generally carry no atom names. The reference structure supplies the pose used to match SDF atoms. The preview displays the first **trajectory** frame. A unique whole-residue element match makes `--select` optional. To pick between copies, use a complete-residue MDAnalysis selection, such as `resindex 5`.

Open `index.html` in the new output directory. It also contains `atom-map.csv` (one-based SDF atom, zero-based topology index), `frames.csv` (original frame index, physical time in ps when available, and stored step when available), and `review.json` (mapping, first-frame pocket coordinates centered on the ligand in angstroms, trajectory summary and source filenames). These outputs stay local. Input trajectories are opened through a temporary path so XTC indexing does not add files to the simulation directory.

## Measure contacts in a trajectory segment

After installation, run the analyzer from your terminal. This example inspects the first 100 source frames.

```sh
ligpeek analyze \
  --structure system.pdb --trajectory production.xtc --ligand-sdf jmc_28.sdf \
  --select "chainID X and resid 0 and resname L1" \
  --start 0 --stop 100 --stride 1 --output contacts-jmc28
```

Open `contacts-jmc28/index.html` locally. Select a **ligand SDF atom** and an **interaction** to see the receptor partners, source frame ranges and observed start and end times. For a hydrogen bond the ligand anchor is its donor or acceptor heavy atom. You can also select a mapped donor hydrogen. For stacking, selecting any member of the ligand ring retrieves that ring's contacts.

`--start` is inclusive, `--stop` is exclusive, and `--stride` counts saved source frames. Omitting all three analyzes the entire trajectory. The Stage 1 options `--topology`, `--select` and `--atom-map` work with both commands. Use an all-atom protein with explicit hydrogens and a ligand SDF consistent with the simulated protonation state. For PDB input, OpenMM resolves standard covalent connectivity using residue templates and CONECT records. A separate bonded topology, such as PSF, supplies its own connectivity. Protein bond orders and formal charges are inferred with the MDAnalysis RDKit converter on the complete protein.

| Output | Contents |
| --- | --- |
| `contacts.csv` | One row per observed atom pair or ring pair per frame. Includes rule, ligand SDF anchors, atom names and topology indices on both sides, receptor chain/segment/residue/insertion identifiers, distance and applicable angles. Hydrogen bonds include the donor hydrogen index. |
| `frames.csv` | One row per analyzed source frame, including frames with zero contacts, source time when available, stored step when available and counts per type. |
| `events.csv` | One row per uninterrupted run of the same contact across consecutive analyzed samples. Distinct receptor atoms, donor hydrogens or rings have distinct IDs. A gap in the sampled observations starts a new run. |
| `atom-map.csv` | One-based SDF atoms and zero-based topology indices. A trajectory-only hydrogen has a topology index and a blank SDF index. |
| `analysis.json` | Input files, mapping, rule parameters, software versions, analyzed range, hydrogen coverage and per-type totals. |

All spatial measurements are in angstroms and angles are in degrees. Each frame uses its own unit cell. The analyzer first reconstructs bonded fragments within the ligand and each residue, then evaluates contacts across periodic images. Both atom positions and ring centroids participate in the neighbor search. Frames without a stored cell use Cartesian distances. SMARTS matching uses the full covalent graph, including bonds between residues. All simultaneous ProLIF matches are retained.

| Interaction | Geometry and chemical typing |
| --- | --- |
| Hydrogen bond | Typed donor and acceptor, donor heavy atom to acceptor distance ≤3.5 Å, D-H-A angle 130 to 180°. Ligand-donor and ligand-acceptor directions are recorded separately. |
| Hydrophobic | Two ProLIF hydrophobic sites within 4.5 Å. |
| Salt bridge | Oppositely charged ProLIF sites within 4.5 Å, including eligible resonance-equivalent atoms. |
| Face-to-face π-stacking | Five- or six-member aromatic ring centroids within 5.5 Å, plane angle ≤35°, at least one ring normal within 33° of the line between centroids. |
| Edge-to-face π-stacking | Centroids within 6.5 Å, plane angle 50 to 90°, a normal within 30° of the line between centroids and ProLIF's plane-intersection distance ≤1.5 Å. |

The spatial and angular cutoffs use ProLIF 2.2.3. Angles between ring planes and between normals and centroid vectors are reported in their acute convention. SDF chemistry identifies ligand features. A hydrogen omitted from the SDF can participate if the simulation contains it with a unique covalent parent. When a ligand donor lacks hydrogen coordinates, the report flags the affected SDF site and its ligand-donor observations are incomplete.

A contact observation represents one sampled geometry. Counts can exceed the number of frames because several contacts can coexist. A run joins adjacent **analyzed** samples. A stride greater than one leaves intermediate source frames unobserved. The HTML displays up to 5,000 completed runs and links to the full CSV files.

## Mapping and display

The reader first tests for unique element-matched positions within 0.02 Å of the input SDF in the reference coordinate frame. It checks the ligand bond graph when the topology supplies one. Otherwise, a ligand in a different pose needs a unique element- and connectivity-preserving correspondence, or an explicit assignment. Symmetry is handled conservatively. When identification is ambiguous, inspect the ligand independently and supply `--atom-map confirmed.csv` with columns `sdf_atom,topology_index`. Confirmations must cover the relevant atoms once, preserve elements, and respect available topology bonds. Compare protonation and stereochemistry when using an SDF from another source. Single-residue ligands with either consistently explicit or omitted hydrogens are supported. If only one input has explicit hydrogens, the mapping covers their common heavy atoms.

The 3D pose includes protein residues with a heavy atom within 5 Å of a ligand heavy atom, imaged around the ligand when periodic box information is present. Gray strokes illustrate local covalent geometry within those residues. The atom review does not calculate receptor-ligand interactions. Use the arrow keys in the pose panel to rotate or the atom selector for keyboard selection.

## Validation

| Input combination exercised | Coverage |
| --- | --- |
| PDB + XTC + ligand SDF | TYK2 conventional production trajectory, 5,000 frames |
| PDB + PSF + DCD + ligand SDF and confirmed heavy-atom map | Two separate protein–ligand runs imported through Chrome. Ten frames from one system and 100 from another, including an export across the 64-frame chunk boundary. |
| PDB + PSF + XTC | Controlled geometry tests including simultaneous contacts, empty frames, ambiguous copies and input mismatches |
| Coordinate-only PDB trajectory | Untimed frame selection and rejection of physical-time export |

The two DCD acceptance tests started from the original simulation files on a clean Linux installation. Both exposed an ambiguous hydrogen assignment. Heavy atoms were checked against the named preparation ligand and production PSF before retrying the picker. The ten-frame browser and CLI outputs matched byte for byte. A separate MDTraj reader remeasured the geometry of all 37 and 1,603 observations, respectively, from the original DCDs. Offline HTML playback was tested in Chrome with networking disabled. Other formats offered by the reader have less test coverage.

Run the focused validation cases using `PYTHONPATH=src python -m unittest discover -s tests -v`.

With MDTraj installed, independently check a short XTC result using `python tests/validate_xtc.py contacts-jmc28 production.xtc`. The audit reads the raw XTC, checks source times, remeasures distances and angles, tests each observed contact identity on every sampled frame, and rebuilds the reported runs. Controlled geometries in the test suite cover both stacking modes, donor directions, ionic resonance partners, simultaneous contacts, an empty frame and a contact that disappears and returns.

The player audit also checks exported atom identities, geometry and covalent distances against the original XTC with `python tests/audit_player.py tyk2-player contacts-jmc28 production.xtc`. MDTraj is needed for these two independent audits.

The built Mol* renderer and its third-party notices ship with the Python package. To rebuild it from the readable adapter, use Node 22 or newer and run `npm ci --prefix viewer-build` followed by `npm run build --prefix viewer-build`. For the browser integration test, generate controlled exports with `python tests/test_movie.py --fixtures /tmp/contact-fixtures`. Run `npm run test:browser --prefix viewer-build -- /path/to/full-tyk2-player /path/to/first-100-player /tmp/contact-fixtures`. Set `CHROME_PATH` to a Chrome or Chromium executable, or install the Playwright Chromium build. The tests exercise real canvas picking, exact frame stepping, partner changes, overlapping contacts, ring centroids, interval selection, chunk-boundary seeking, a narrow viewport and the 2D fallback when WebGL is unavailable.

## Development acknowledgment

I designed LigPeek’s workflow for following ligand–residue contacts in 2D and inspecting them in the corresponding 3D trajectory frame. I used OpenAI Codex to implement the viewer and integrate the open-source tools credited below.

## Scientific software credits

MDAnalysis handles trajectory and topology reading and periodic geometry. RDKit reads the chemical structure and creates the 2D depiction. NetworkX enumerates graph correspondences, and NumPy handles coordinate arrays. Their project licenses apply to those dependencies. The HTML embeds an original first-frame renderer and a generated RDKit drawing. [MDAnalysis citations](https://www.mdanalysis.org/pages/citations/) · [RDKit](https://www.rdkit.org/) · [NetworkX](https://networkx.org/) · [NumPy](https://numpy.org/)

ProLIF supplies the open-source interaction definitions and detector implementation (Apache 2.0). Cite Cédric Bouysset and Sébastien Fiorucci, *Journal of Cheminformatics* 13, 72 (2021) when using these fingerprints. OpenMM supplies PDB residue templates and MDTraj computes the per-frame DSSP assignments for Cartoon and supplies an independent trajectory validation path. The simplified DSSP classes group helices, extended strands and bridges, and coil. [DSSP method](https://doi.org/10.1002/bip.360221211) [ProLIF paper](https://doi.org/10.1186/s13321-021-00548-6) · [ProLIF interaction reference](https://prolif.readthedocs.io/en/stable/source/modules/interaction-fingerprint.html) · [OpenMM](https://openmm.org/) · [MDTraj](https://mdtraj.org/)

The 3D pocket uses Mol* Canvas3D and a custom shape representation with pickable atom and contact groups. Cite Sehnal et al., *Nucleic Acids Research* 49, W431-W437 (2021). The distributed renderer includes Mol* and the licenses of its bundled dependencies in `assets/third-party-notices.txt`. The 2D pocket contours, time navigation, timeline and analysis integration are original project code. [Mol* paper](https://doi.org/10.1093/nar/gkab314) · [Mol* documentation](https://molstar.org/docs/v5/)

The TYK2–jmc_28 demo uses the Open Free Energy prepared JACS inputs adapted from the public FEP+ benchmark. The 10 ns conventional OpenMM trajectory was generated on Crotone. The public demo contains the binding-pocket coordinates and frame-resolved contacts. [Ross et al. (2023)](https://doi.org/10.1038/s42004-023-01019-9) · [Exact input revision, hashes and license texts](src/ligpeek/assets/tyk2-notices.txt)
