# Input data

The numerical input tables are preserved from the original study. They contain regional aggregate values, not individual-level records.

- `demographics.txt`: 33 rows; total population, initial speaker fraction, annual birth and death rates.
- `mobility.txt`: 34 × 34 destination-by-origin migration rate matrix; the final node represents the exterior reservoir.
- `age_population.txt`: named regions and population totals for ages 0–17, 18–64 and 65+.

The original study drew on regional demographic statistics (Instituto Aragonés de Estadística) and estimates of Aragonese speakers. Some initial fractions were imputed rather than directly measured. Population totals in the demographic and age tables are distinct source snapshots, and the age model follows the original initialization convention. The provenance and redistribution terms of the derived data should be confirmed before external publication.

Original source references include the Aragón annual population census (https://www.aragon.es/-/censo-anual-de-poblacion) and the regional statistics portal (https://servicios3.aragon.es/iaeaxi/tabla.do).

## Geographic boundaries

`comarcas.geojson` is the matched and simplified administrative-boundary snapshot obtained from the Instituto Geográfico de Aragón WFS (`VISOR2D:v101d_comarcas`). The 33 regions are matched using their comarca names and stored in simulation order. Coordinates are exported in EPSG:4326 after topology-preserving simplification at 250 metres in EPSG:25830.

Source and attribution: Instituto Geográfico de Aragón (IGEAR), [Aragón Open Data — Límites administrativos](https://opendata.aragon.es/datos/catalogo/dataset/limites), [WFS service](https://icearagon.aragon.es/Visor2D). Boundary data are attributed under CC BY 4.0 as indicated in the geographic workflow; confirm the source terms before external redistribution. These boundaries are separate from the demographic input tables.
