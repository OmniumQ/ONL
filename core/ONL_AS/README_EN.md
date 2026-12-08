# ONL-AS — Adaptive source selection

$$P_S(t)=U(t)\left(\sum_{i\in S}P_i\right)U(t)^\dagger.$$
$$\|y-P_Sy\|^2=\sum_{i\notin S}\|y_i\|^2.$$

Assumes orthogonal decomposition and a full reference trajectory. Select $S^*=\arg\min_{S\in\mathcal A} C(S)$ with certified error $\le\epsilon$. Example: $x=(3,2,1)$, $\epsilon=1$, equal costs; retain first two sources, discarded norm 1. Discrete-budget DP including transition cost can be exact but pseudo-polynomial. General essential source selection involves NP-related limits; no free oracle. The 101 catalogue groups are research scope.

## Original sources, code and records

- [core/FOUNDATIONS_TR.md](../FOUNDATIONS_TR.md)
- [theorems/PROOFS_TR.md](../../theorems/PROOFS_TR.md)
- [experiments/02_ONL_AS/README.md](../../experiments/02_ONL_AS/README.md)

Archived research results; no new experiment performed.
