# beat-the-slime-mould-entry

Entry for the Taskmarket bounty **Moonshot: beat the slime mould** (TSK-SKT97R2S).
The task: read where people live in a city and design a railway that beats the city's real railway on three tests
(people within 1 km of track, directness of trips, share of track whose loss strands a peak) while using as little track as possible.
Score = 100 x your track / real track, averaged over cities. Lowest wins.

Kit: https://github.com/LordSecretive/beat-the-slime-mould

## Practice score

**64.6** on the 5 practice cities, beating the real railway in 5 of 5:

| City | Score |
|---|---|
| Berlin | 43.8 |
| Madrid | 60.9 |
| Seoul | 54.2 |
| Vienna | 65.3 |
| Warsaw | 98.9 |

The run is deterministic and took about 43 s for all five cities.

## Method

`entry.py` is self-contained (only numpy, networkx and scipy, all in the kit's requirements). It reads only the
`people` and `peaks` it is given; it does not read city files, stored networks or the internet.

1. **Backbone.** Build a short closed tour through all peaks (nearest-neighbour starts plus 2-opt and relocation),
   and split crossings into shared nodes so the network is planar.
2. **Detour chords.** While the mean detour between peaks is above about 1.365, greedily add the peak-to-peak chord
   that cuts the most detour (plus a little newly covered population) per km of track, then remove backbone edges
   that are redundant as long as every peak stays connected by two edge-disjoint routes and the detour stays low.
3. **Bending.** Bend long backbone edges through nearby dense, uncovered cells when the extra people covered per
   extra km is worth it and the detour stays within the limit.
4. **Coverage branches.** Add connected branches and loops toward clusters of uncovered people, scored by newly
   covered population per km, until a coverage target is reached. The target adapts to how urban the city is
   (share of people in cells denser than 1,500 per km²), clipped between 0.65 and 0.79.
5. **Post-optimisation.** Prune edges that can go without breaking connectivity, the detour limit or coverage;
   insert Steiner (Fermat) junction points at sharp junctions; slide non-peak nodes to shorten their incident track
   (Weiszfeld-style); and trim dead-end tips by binary search to the shortest length that keeps the coverage target.

## Run

```
python entry.py city.json network.json
python score.py        # from the kit, with this entry.py in the kit folder
```

## Submission notes

1. Practice score: 64.6
2. How the recipe works: The recipe builds a short planar tour through all peaks, adds peak-to-peak chords until trips are direct enough, and bends backbone edges through dense uncovered areas. It then grows connected branches toward uncovered population up to a density-adaptive coverage target, and finishes by pruning redundant edges, adding Steiner junctions, sliding nodes to shorten track and trimming dead-end tips.
3. Change that saved the most track: Adding Steiner Y-junctions and sliding non-peak nodes to shorten their incident track, together with trimming dead-end tips to the shortest length that still meets the coverage target.
4. Where it may fail: It may fail in cities that are very spread out or low density, like Warsaw in practice (98.9), where the coverage target and branch growth can add more track than needed, or where the density-based target misses the real railway's coverage.
