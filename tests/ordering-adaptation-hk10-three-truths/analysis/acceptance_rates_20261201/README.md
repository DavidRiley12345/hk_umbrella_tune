> Historical copy from [README.md](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/analysis/acceptance_rates_20261201/README.md); original retained. Commands and relative paths may refer to the original location.

# Acceptance rates for the three HK10-year truth points

Realized acceptance is inferred from saved state changes and reconciled
against every worker's final accepted-step count. NO/IO denotes the
**source ordering before the proposal**, including both local and flip
proposals. It is not the subset targeted at 23% by Robbins-Monro.

Rates are proposal-weighted across all 30 windows per truth.

| Fit | Period | Ordering | Proposals | Accepted | Acceptance | Mean accProb |
|---|---|---|---:|---:|---:|---:|
| dcp_m1601 | full_chain | total | 14,999,970 | 1,301,477 | 8.677% | 8.675% |
| dcp_m1601 | full_chain | NO | 14,999,859 | 1,301,461 | 8.676% | 8.675% |
| dcp_m1601 | full_chain | IO | 111 | 16 | 14.414% | 15.431% |
| dcp_m1601 | rm_adaptation | total | 10,499,970 | 1,006,691 | 9.588% | 9.589% |
| dcp_m1601 | rm_adaptation | NO | 10,499,970 | 1,006,691 | 9.588% | 9.589% |
| dcp_m1601 | rm_adaptation | IO | 0 | 0 | n/a | n/a |
| dcp_m1601 | frozen | total | 3,000,000 | 286,102 | 9.537% | 9.522% |
| dcp_m1601 | frozen | NO | 3,000,000 | 286,102 | 9.537% | 9.522% |
| dcp_m1601 | frozen | IO | 0 | 0 | n/a | n/a |
| dcp_zero | full_chain | total | 14,999,970 | 1,311,578 | 8.744% | 8.745% |
| dcp_zero | full_chain | NO | 9,104,031 | 777,721 | 8.543% | 8.539% |
| dcp_zero | full_chain | IO | 5,895,939 | 533,857 | 9.055% | 9.063% |
| dcp_zero | rm_adaptation | total | 10,499,970 | 1,013,649 | 9.654% | 9.657% |
| dcp_zero | rm_adaptation | NO | 6,382,079 | 601,386 | 9.423% | 9.421% |
| dcp_zero | rm_adaptation | IO | 4,117,891 | 412,263 | 10.012% | 10.022% |
| dcp_zero | frozen | total | 3,000,000 | 287,899 | 9.597% | 9.595% |
| dcp_zero | frozen | NO | 1,823,139 | 171,458 | 9.405% | 9.395% |
| dcp_zero | frozen | IO | 1,176,861 | 116,441 | 9.894% | 9.905% |
| dcp_p1601 | full_chain | total | 14,999,970 | 1,318,723 | 8.792% | 8.789% |
| dcp_p1601 | full_chain | NO | 4,793,245 | 443,196 | 9.246% | 9.247% |
| dcp_p1601 | full_chain | IO | 10,206,725 | 875,527 | 8.578% | 8.574% |
| dcp_p1601 | rm_adaptation | total | 10,499,970 | 1,019,499 | 9.710% | 9.707% |
| dcp_p1601 | rm_adaptation | NO | 3,363,562 | 341,582 | 10.155% | 10.156% |
| dcp_p1601 | rm_adaptation | IO | 7,136,408 | 677,917 | 9.499% | 9.495% |
| dcp_p1601 | frozen | total | 3,000,000 | 288,858 | 9.629% | 9.626% |
| dcp_p1601 | frozen | NO | 960,420 | 96,721 | 10.071% | 10.072% |
| dcp_p1601 | frozen | IO | 2,039,580 | 192,137 | 9.420% | 9.417% |

## Selections and outputs

- Full chain: steps 1-499999; step 0 is excluded because its source state is not saved.
- RM adaptation: steps 50001-399999, including proposals excluded from RM updates.
- Frozen: steps 400000-499999.
- No samples in a sector means an undefined rate, not zero acceptance.
- Accepted crossings are counted, but rejected cross-order attempts cannot be identified.
- These statistics do not establish convergence or provide independent-binomial error bars.

[Per-window statistics](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/analysis/acceptance_rates_20261201/results/acceptance_by_window_period_ordering.csv)
| [Pooled statistics](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/analysis/acceptance_rates_20261201/results/acceptance_pooled_by_truth_period_ordering.csv)
| [Method](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/analysis/acceptance_rates_20261201/results/method.json)
| [Analysis script](analyze_acceptance_rates.py)
