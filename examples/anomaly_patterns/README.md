# Anomaly Patterns and Higher-Order boundary Anomalies of Topological Crystalline States

- [boundary_s4_s6.g](boundary_s4_s6.g) computes mobile and constrained point anomalies for $S_4$ and $S_6$.
- [anomaly_patterns_spin_bdg.g](anomaly_patterns_spin_bdg.g) constructs a spin superconductor's symmetry algebra and shows how to compute its boundary patterns.
- [calculate_low_dimensional_anomaly_patterns.g](calculate_low_dimensional_anomaly_patterns.g) computes the two-dimensional $C_{4v}$ spin-half AII pattern table and includes an optional catalog calculation.

To run the point-anomaly examples in GAP:

```gap
LoadPackage("freefermionicSPT");;
ReadPackage("freefermionicSPT", "examples/anomaly_patterns/boundary_s4_s6.g");;
```
