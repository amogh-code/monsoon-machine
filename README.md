# Monsoon machine

Warm the sea. Watch India's rain move.

**Play: https://amogh-code.github.io/monsoon-machine/**

![A live monsoon season, painted](docs/shots/cover.jpg)

A real three-dimensional atmosphere, written from scratch in C, runs in your browser. Drag across the ocean to warm or cool it and it simulates June to September again, while an instant answer tells you what to expect on average.

Built by Amogh Sai Krishnan. More at [All my cool projects](https://amogh-code.github.io/).

## Does it work?

It was given only the sea temperatures of 77 real years, 1950 to 2026.

![Measured against simulated](docs/shots/proof.jpg)

Averaged over 6 runs of each year, its all-India rain follows the measured rain with a correlation of 0.41 (1 is perfect, 0 is none), and it gets the right side of normal in 53 of 77 years. It got 9 of 12 big droughts on the dry side. It missed 1974, 1979 and 2009.

The map of which warm seas dry India out, worked out from its own rain, matches the measured one with a pattern correlation of 0.83.

## What is inside

| Folder | What |
|---|---|
| `engine/src` | The atmosphere: global spectral dynamics (T30, eight levels, 30-minute steps), rain, clouds, radiation, surface |
| `engine/tools` | Season runner and calibration tools |
| `engine/test` | Maths checks, and a full season through the shipped browser build |
| `experiments` | Python that prepared the data, corrected the average climate, replayed the years and fitted the instant answer |
| `data-prep` | Coastlines and the 36 rain regions |
| `docs` | The page. No build step, no server, no tracking |

```sh
cd engine
make build/monsoon.wasm     # needs clang, lld and wasi-libc
make test
python3 -m http.server -d ../docs
```

## How honest is it

- The engine's average winds and temperatures are corrected with a fixed seasonal push learned from the 1990 to 2019 average climate. It never saw which years were wet or dry.
- Its rain swings about twice as hard as real rain. Every departure is scaled by one fixed number (0.45), the ratio of the two spreads.
- Regional rain is the measured normal of a region times the engine's change there.
- The ocean does not respond to the air. It is not a forecast.

## Data and credits

- Ocean temperatures and average climate: ERA5, Copernicus Climate Change Service. Contains modified Copernicus Climate Change Service information. Neither the European Commission nor ECMWF is responsible for any use made of it.
- Measured rain: India Meteorological Department. The 2026 figure: Down To Earth.
- District outlines: DataMeet, CC BY 4.0, merged into the 36 meteorological subdivisions. Coastlines: Natural Earth.
- Column physics: an independent implementation of the published description by Molteni (2003) and Kucharski and colleagues. No code from the original model is used.
- Fonts: Rozha One and Laila, SIL Open Font License.

## The start page

`index.html` is the start page: what this is, how to use it, then Start. The project itself is `play.html` beside it. The start page is written by [`start/make.mjs`](https://github.com/amogh-code/amogh-code.github.io/tree/main/start) in the home page repo, so change it there. Links with a `?` or `#` skip straight to `play.html`.
