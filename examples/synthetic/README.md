# Synthetic demo output

Simulated terrain, not a real site. Created by `python -m flood_lab demo`. For real data, see the [Logan River](../logan/README.md) and [runoff](../runoff/README.md) pages.

![Synthetic terrain and delineated drainage](preview.png)

The demo carves a branching valley network into random terrain with a simple erosion model, digs a closed depression, fills it, resolves flow paths, delineates the largest catchment and calculates runoff for 100 mm rainfall and CN=75. It also illustrates DEM error comparison on separately generated paired survey samples. None of those samples are field observations.
