# FAST fixed covariance experiment

True logs for G/A/AG; archived B prediction decomposition is approximate only. No attitude GT; world initially not strictly gravity aligned. Criteria are fixed operational limits, not statistical CI. Pitch decomposition does not assign causal shares.

|bag|cell|SE3 ATE m|yaw H m|yaw V m|tilt end deg|g angle end deg|predict/update pitch sum deg|criteria|
|---|---|---:|---:|---:|---:|---:|---|---|
|20260719_230230_15|B archived|5.5818|4.2808|58.6406|—|—|approximate only|reference|
|20260720_092125_104|B archived|1.9945|0.8663|4.7507|—|—|approximate only|reference|
|20260720_151037|B archived|180.1353|175.2677|655.6679|—|—|approximate only|reference|
|20260720_151037|G|182.1888|177.6502|653.8108|28.764|22.364|-19.537 / -2.010|{'long_vertical_half': False, 'end_tilt_5deg': False, 'end_gravity_world_angle_5deg': False}|
|20260719_230230_15|G|5.6501|4.3468|58.8500|9.000|5.428|-8.821 / -0.058|{'all_three_metrics_within_1_05_baseline': True}|
|20260720_092125_104|G|1.9891|0.8841|4.7652|8.638|4.472|8.675 / -1.473|{'all_three_metrics_within_1_05_baseline': True}|
|20260720_151037|A|172.9584|164.9576|611.6008|24.100|19.877|1.954 / -19.127|{'long_vertical_half': False, 'end_tilt_5deg': False, 'end_gravity_world_angle_5deg': False}|
|20260720_151037|AG|167.9109|155.9034|597.3201|23.657|19.479|-16.080 / -0.761|{'long_vertical_half': False, 'end_tilt_5deg': False, 'end_gravity_world_angle_5deg': False}|
|20260719_230230_15|A|5.5849|4.3243|58.6134|8.943|6.421|-7.336 / -1.489|{'all_three_metrics_within_1_05_baseline': True}|
|20260720_092125_104|A|2.0312|0.8879|4.7990|8.579|4.394|10.624 / -3.502|{'all_three_metrics_within_1_05_baseline': True}|
|20260719_230230_15|AG|5.6171|4.3261|58.6761|8.976|6.423|-8.991 / 0.131|{'all_three_metrics_within_1_05_baseline': True}|
|20260720_092125_104|AG|1.9598|0.8830|4.7276|8.683|4.420|8.691 / -1.422|{'all_three_metrics_within_1_05_baseline': True}|

WITHDRAWAL: Historical A/AG runs invalid because YAML string fell back to default. See EXECUTION-CORRECTION.md and INVALID-INTERVENTIONS.json. Current valid runs: 9/9.
Evaluate only current valid rows against fixed criteria; historical A/AG metrics must not be used as valid interventions.

Lower ba Q is not a hard ba magnitude bound. The fixed intervention failing its predicted improvement does not prove ba coupling absent. Original B has no true prediction/P logs; do not invent baseline P. Full true state/P end/peak and AG-G / AG-A contrasts are in state-summary.json.
