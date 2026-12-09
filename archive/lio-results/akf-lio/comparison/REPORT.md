# Five-algorithm Bunker position comparison

Same fixed association/alignment protocol; existing outputs and metrics retained. Different initialization/time conventions and near-range filters prevent a controlled estimator ranking. Unknown RTK antenna lever arm and I0 assumption remain. Long AKF trajectory diverges severely despite complete output coverage.

| Bag | Algorithm | Matched | SE3 ATE / m | yaw H / m | yaw V / m |
|---|---|---:|---:|---:|---:|
| 20260719_230230_15 | dlio | 1648 | 6.312 | 2.770 | 29.538 |
| 20260719_230230_15 | fastlio2 | 1797 | 5.582 | 4.281 | 58.641 |
| 20260719_230230_15 | bievr-lio | 1797 | 4.950 | 1.264 | 24.987 |
| 20260719_230230_15 | kiss-icp | 1800 | 5.980 | 5.568 | 66.375 |
| 20260719_230230_15 | akf-lio | 1800 | 4.994 | 4.078 | 54.978 |
| 20260720_092125_104 | dlio | 1720 | 2.127 | 0.645 | 5.576 |
| 20260720_092125_104 | fastlio2 | 1791 | 1.995 | 0.866 | 4.751 |
| 20260720_092125_104 | bievr-lio | 1797 | 2.052 | 0.776 | 6.073 |
| 20260720_092125_104 | kiss-icp | 1800 | 1.210 | 1.027 | 6.838 |
| 20260720_092125_104 | akf-lio | 1800 | 2.269 | 0.847 | 5.220 |
| 20260720_151037 | dlio | 8315 | 213.978 | 265.606 | 823.943 |
| 20260720_151037 | fastlio2 | 9010 | 180.135 | 175.268 | 655.668 |
| 20260720_151037 | bievr-lio | 9043 | 183.560 | 293.532 | 969.369 |
| 20260720_151037 | kiss-icp | 9046 | 77.793 | 74.741 | 104.277 |
| 20260720_151037 | akf-lio | 9046 | 46790.209 | 10901.500 | 46111.557 |
