# 8-bit Cellular Automaton — Non-Equilibrium Statistical Mechanics

An interactive cellular automaton for exploring non-equilibrium statistical mechanics. Each cell holds an 8-bit value and updates via a hash-mixed neighbourhood rule. The system is visualised through a **surprisal map** — cells are coloured by how statistically unexpected their local neighbourhood pattern is.

**[▶ Run in browser](https://YOURUSERNAME.github.io/ca-nonequilibrium/ca.html)**

![screenshot placeholder](screenshot.png)

## What it does

- Runs a 512×512 grid of 8-bit cells with a tuneable update rule
- Computes the frequency of every 3×3 neighbourhood pattern each frame using an open-addressing hash table
- Colours each cell by the **surprisal** (log-frequency) of its neighbourhood — rare patterns are bright, common ones are dark
- Lets you capture an **equilibrium distribution** by pressing `[E]` one or more times (averaged over snapshots), then tracks how the live distribution diverges from it over time
- Shows the **probability distribution** of the top N patterns as a live curve chart, with the equilibrium reference overlaid
- Tracks **novel pattern count** and **average surprisal** over time in inset plots

## Controls

| Key | Action |
|-----|--------|
| `SPC` | Pause / resume |
| `F` | Step one frame |
| `R` | Re-initialise grid |
| `S` | Randomise update rule |
| `V` | Toggle surprisal / raw cell view |
| `E` | Capture equilibrium snapshot (press multiple times to average) |
| `A` | Clear equilibrium |
| `P` | Show / hide probability chart |
| `L` | Toggle log / linear Y axis in chart |
| `0` | Reset zoom |
| Scroll | Zoom in/out on grid |
| RMB / MMB | Pan |
| LMB | Inject random noise at cursor |

## Building

Requires [raylib](https://www.raylib.com/) 4.x. Clone raylib alongside this repo:

```bash
git clone https://github.com/raysan5/raylib.git
```

### Native (Linux)

```bash
make
./ca
```

### Web (Emscripten)

Install [emsdk](https://emscripten.org/docs/getting_started/downloads.html), then:

```bash
# Build raylib for WASM (one-time)
cd raylib/src
make PLATFORM=PLATFORM_WEB -B
cd ../..

# Build the CA
make web

# Serve locally
make serve
# open http://localhost:8080/ca.html
```

## Parameters

All tuneable at runtime via the right-hand panel:

- **Dead-rule inertia** — higher values freeze more cells each step (more structure, less chaos)
- **Trickle rate** — random noise injected per frame (drives the system away from equilibrium)
- **Surprisal ceiling** — scales the colour mapping; lower = more sensitive to rare patterns
- **Sim steps/sec** — simulation speed, independent of the 60 fps UI

## How the surprisal view works

Each frame, every 3×3 neighbourhood is hashed and counted. The count for a cell's neighbourhood is mapped through `s = 1 - log(count) / log(ceiling)` to a brightness value. Patterns seen many times → black. Patterns seen rarely or never → white.

When an equilibrium is captured with `[E]`, the probability chart shows how the current distribution compares to the reference — the dotted vertical line separates known equilibrium patterns (left) from novel patterns that emerged after capture (right).

## License

MIT
