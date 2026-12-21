# Borgomanero at dusk

A walk-around 3D model of Borgomanero (Novara, Italy) in a single HTML file: real street layout and building
footprints, surveyed building heights, the Agogna in its channel, Monte Rosa on the horizon, and a slider that
takes the town from afternoon to night.

Open `index.html` in a recent desktop browser (WebGL 2). No server, no libraries, no network access needed.

## Controls

| | |
|---|---|
| Drag | look around |
| W A S D / arrow keys | move (left and right arrows turn) |
| Q / E | down / up |
| Shift | faster |
| Double-click (double-tap) | go to that spot |
| C, or the camera button | next view |
| M | add a pin of your own on the spot under the pointer |
| L | list the pins; confirm (✓) or dismiss (×) candidates, export or import as a file |
| V | show or hide the layer of pins |
| , and . or the slider | time of day |
| Space | pause |
| F | fullscreen |
| P | show the position readout |

Positions are in metres from Piazza Martiri: x east, z south.

## What is real and what is not

- **Streets, buildings, land cover, river, railway**: from the data sources below.
- **Building heights**: surveyed values from the regional database inside the comune. Outside it, and for the few
  hundred volumes the survey leaves without a height, heights are estimated from the building type.
- **Roof shapes**: generated (hipped roofs fitted to each footprint), not surveyed.
- **Landmarks** (Collegiata, statue of the Immacolata, station, Villa Marazza, Oratorio, ex GIL, Scuola Dante, Liceo,
  Don Bosco, Hotel Ramoverde): modelled by hand from photographs. Bell-tower heights and a few other dimensions are
  measured off photographs rather than surveyed; they are marked as such in `build/prep.py` and `build/template.html`.
- **Bars and people**: five places (JacoVino, Martini, Durty Nelly's, Alì Babà e i 40 panini, The Brews) have a
  shopfront, outdoor tables and a crowd. Their positions come from public listings; the shopfronts are stylised,
  and the signs are plain lettering, not the businesses' logos.
- **Cars, train, ducks, herons, people**: animated decoration.

## Rebuilding

```
build/prep.py        reads the source data and writes build/data.b64 (packed geometry) and build/head.json
build/template.html  the page: shaders, geometry, landmarks, camera, animation
build/build.py       inlines data.b64 into the template and writes the page
```

`build/data.b64` is included, so the page can be rebuilt after editing the template without the source data:

```
cd build && python3 build.py ../index.html
```

Running `prep.py` needs Python 3 with numpy, scipy, shapely, pyproj and mapbox_earcut, and these files in `data/`
(not stored in this repository):

| File | What | Where from |
|---|---|---|
| `osm_raw.json` | buildings, roads, railways, water, land use for the town | OpenStreetMap via the Overpass API, area 45.672–45.728 N, 8.430–8.498 E |
| `osm_region.json` | spot heights, lakes, rivers, place names for the surrounding region | OpenStreetMap via the Overpass API, area 45.30–46.35 N, 7.35–9.15 E |
| `osm_shops.json` | named shops and amenities | OpenStreetMap via the Overpass API |
| `bdtre/bdtre.gpkg` | BDTRE 2026 GeoPackage for the comune of Borgomanero | Geoportale Piemonte |
| `L32.zip` | 3 arc-second elevation tiles, zone L32 | Viewfinder Panoramas |

The Overpass queries used to fetch the three OpenStreetMap files are not included.

## Data and credits

- Map data © [OpenStreetMap](https://www.openstreetmap.org/copyright) contributors, available under the Open Database License.
- BDTRE 2026 (Base Dati Territoriale di Riferimento degli Enti) © Regione Piemonte, from the
  [Geoportale Piemonte](https://www.geoportale.piemonte.it/), published as open data with attribution.
- Relief: digital elevation data by Jonathan de Ferranti, [Viewfinder Panoramas](https://viewfinderpanoramas.org/).
  Check the terms on that site before reusing the terrain.
- Landmarks were modelled with reference to photographs on Wikimedia Commons and to the author's own reference
  screenshots; no photographs are included.
- The idea, and the layout of the control bar, follow *A procedural city* by George Yohng.

This repository does not yet state a licence for its own code.

## The layer of pins

`build/findings.json` is baked into the page as a layer of pins that can be switched on and off (V).
Red pins are buildings visible in the satellite view that are not in the cadastral map of the Agenzia delle Entrate
(checked by hand). Orange pins are candidates from an automatic comparison of the satellite view with the cadastral map
over the central 400 × 400 m; they are unverified, several are likely false alarms, and the comparison is only good to
about 3–5 m. "Not in the cadastral map" says nothing about whether a building was permitted.
