# Execution correction (original preregistration unchanged)

Parent audit discovered A/AG config b_acc_cov: 1e-06 parsed as string by ROS PyYAML YAML1.1. C++ param<double> probe returns false and default1e-4 for that string. Thus prior A/AG six formal runs are invalid interventions. Their trajectories/logs/metrics remain preserved with intervention-validation.json. Previously claimed A/AG results and final acceptance are withdrawn. G three runs remain valid.

Corrected serialization uses decimal 0.000001, same pre-registered covariance value. Add configuration type/value, prelaunch parameter-server type/value, and C++ actual-read/IMU-member value guards. New binary only adds a startup read-only effective-parameter record. Run corrected A and AG each long plus both short bags,1x serial, without changing any fixed parameter or evaluation criterion. Summaries use valid G plus corrected six, invalid history separate. Original PREREGISTRATION.md unchanged.
