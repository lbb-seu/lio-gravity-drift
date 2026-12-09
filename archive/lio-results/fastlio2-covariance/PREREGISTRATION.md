# FAST covariance controlled experiment — registered before runs

User prediction: G little change; A improves; AG best or close to A. No outcome-based parameter changes.

Only differences: G ba=1e-4 bg=1e-3; A ba=1e-6 bg=1e-4; AG ba=1e-6 bg=1e-3. B archived default both1e-4. All are direct covariance Q values (not std). Keep Ouster64 blind4m, identity extrinsics, offset0, extrinsic estimation false, existing filtering/deskew/iterations unchanged. No hardware datasheet claims.

Run order: instrumented B25s versus original binary same25s verification; then G,A,AG full long bag at1x; then G,A,AG each two180s bags at1x, serial. All three cells complete without selecting best/early stopping; crashes/resource danger retained as failures. No pointcloud saved. Inputs and archived results unchanged.

Fixed operational success criteria: long yaw vertical RMSE <=0.5 archived B; final geometric tilt acos(Rzz) and gravity angle to -worldZ approximately <=5deg (initial FAST g already4.33deg, not absolute attitude truth). Short packets all SE3 ATE/yaw horizontal/yaw vertical RMSE <=1.05 archived B; report absolute changes, this is not statistical CI. Pitch path decomposition expected to change; quantify Euler predict/update sums and local SO3 logs separately, no causal percentages. Improvement in FAST only supports influence, not common cause across algorithms.

Archived B has approximate reconstructed prediction only, no true prediction/P logs. Three cells have true pre/post. Do not misrepresent them as equivalent mechanism evidence. Additional full baseline only by parent decision.
