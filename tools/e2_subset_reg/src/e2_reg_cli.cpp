#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "e2/registration.hpp"
#include "e2/scan_io.hpp"
#include "e2/so3.hpp"
#include "e2/subsets.hpp"
#include "e2/voxel_map.hpp"

namespace {

struct FrameFlag {
  int is_gt_jump_pm2 = 0;
  int is_low_speed = 0;
  double speed_mps = 0.0;
};

struct CliArgs {
  std::string mode = "run";  // run | calibrate
  std::string seq_dir;
  std::string poses_path;
  std::string timestamps_path;
  std::string out_csv;
  std::string frame_flags_path;
  std::string data_mode = "real";  // real | ctrl_syn | ctrl_pos_002 | ctrl_pos_005
  std::string map_pose_source = "gt";
  int start_frame = 300;
  int end_frame = -1;
  int step = 5;
  int map_window = 300;
  double dt_ms = 0.0;
  double ext_roll_deg = 0.0;
  double ext_pitch_deg = 0.0;
  double ext_yaw_deg = 0.0;
  double init_pitch_deg = 0.0;
  int cal_passes = 1;
  uint64_t seed = 42;
  int threads = 8;
  bool freeze_normals = false;
  bool corner_filter = false;
  bool intra_half_maps = false;
  bool shared_translation = false;
  double map_tilt_roll_deg = 0.0;
  double map_tilt_pitch_deg = 0.0;
  e2::FilterConfig fcfg;
};

CliArgs parse_args(int argc, char** argv) {
  CliArgs a;
  for (int i = 1; i < argc; ++i) {
    std::string k = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error("Missing value for " + k);
      return argv[++i];
    };
    if (k == "--mode") a.mode = next();
    else if (k == "--seq-dir") a.seq_dir = next();
    else if (k == "--poses") a.poses_path = next();
    else if (k == "--timestamps") a.timestamps_path = next();
    else if (k == "--out-csv") a.out_csv = next();
    else if (k == "--frame-flags") a.frame_flags_path = next();
    else if (k == "--data-mode") a.data_mode = next();
    else if (k == "--map-pose-source") a.map_pose_source = next();
    else if (k == "--start-frame") a.start_frame = std::stoi(next());
    else if (k == "--end-frame") a.end_frame = std::stoi(next());
    else if (k == "--step") a.step = std::stoi(next());
    else if (k == "--map-window") a.map_window = std::stoi(next());
    else if (k == "--dt-ms") a.dt_ms = std::stod(next());
    else if (k == "--ext-roll-deg") a.ext_roll_deg = std::stod(next());
    else if (k == "--ext-pitch-deg") a.ext_pitch_deg = std::stod(next());
    else if (k == "--ext-yaw-deg") a.ext_yaw_deg = std::stod(next());
    else if (k == "--init-pitch-deg") a.init_pitch_deg = std::stod(next());
    else if (k == "--cal-passes") a.cal_passes = std::stoi(next());
    else if (k == "--seed") a.seed = std::stoull(next());
    else if (k == "--threads") a.threads = std::min(8, std::max(1, std::stoi(next())));
    else if (k == "--point-filter-num") a.fcfg.point_filter_num = std::stoi(next());
    else if (k == "--blind") a.fcfg.blind = std::stof(next());
    else if (k == "--det-range") a.fcfg.det_range = std::stof(next());
    else if (k == "--filter-size-surf") a.fcfg.filter_size_surf = std::stof(next());
    else if (k == "--filter-size-map") a.fcfg.filter_size_map = std::stof(next());
    else if (k == "--freeze-normals") a.freeze_normals = true;
    else if (k == "--corner-filter") a.corner_filter = true;
    else if (k == "--intra-half-maps") a.intra_half_maps = true;
    else if (k == "--shared-translation") a.shared_translation = true;
    else if (k == "--max-range") a.fcfg.max_range = std::stof(next());
    else if (k == "--cone-delta-deg") a.fcfg.cone_delta_deg = std::stod(next());
    else if (k == "--map-tilt-deg") {
      a.map_tilt_roll_deg = std::stod(next());
      a.map_tilt_pitch_deg = std::stod(next());
    }
    else throw std::runtime_error("Unknown arg: " + k);
  }
  return a;
}

std::unordered_map<int, FrameFlag> load_frame_flags(const std::string& path) {
  std::unordered_map<int, FrameFlag> m;
  if (path.empty()) return m;
  std::ifstream ifs(path);
  if (!ifs) throw std::runtime_error("Failed to open frame flags: " + path);
  std::string line;
  while (std::getline(ifs, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    int idx = 0;
    FrameFlag ff;
    if (iss >> idx >> ff.is_gt_jump_pm2 >> ff.is_low_speed >> ff.speed_mps) {
      m[idx] = ff;
    }
  }
  return m;
}

std::vector<Eigen::Vector3f> pre_voxelize_frame_earliest(const std::vector<Eigen::Vector3f>& pts,
                                                         float voxel_size) {
  std::unordered_map<e2::VoxelKey, Eigen::Vector3f, e2::VoxelKeyHash> grid;
  grid.reserve(pts.size());
  for (const auto& p : pts) {
    grid.try_emplace(e2::to_voxel_key(p.x(), p.y(), p.z(), voxel_size), p);
  }
  std::vector<Eigen::Vector3f> out;
  out.reserve(grid.size());
  for (const auto& kv : grid) out.push_back(kv.second);
  return out;
}

struct CsvRow {
  int frame_idx = 0;
  int64_t ts_ns = 0;
  std::string map_pose_source;
  std::string data_mode;
  std::string variant;
  std::string subset_id;
  int m_target = 0;
  int n_input = 0;
  int n_eff = 0;
  int n_iters = 0;
  int converged = 0;
  int failed = 1;
  double e_roll = 0.0;
  double e_pitch = 0.0;
  double e_yaw = 0.0;
  double t_err_x = 0.0;
  double t_err_y = 0.0;
  double t_err_z = 0.0;
  double t_err_norm = 0.0;
  double res_mean = 0.0;
  double inj_roll = 0.0;
  double inj_pitch = 0.0;
  double inj_yaw = 0.0;
  int is_gt_jump_pm2 = 0;
  int is_low_speed = 0;
  double speed_mps = 0.0;
};

int run_registration(const CliArgs& args) {
  auto t_start = std::chrono::steady_clock::now();
  omp_set_num_threads(args.threads);

  auto ts_ns = e2::load_timestamps_ns(args.timestamps_path);
  auto traj = e2::load_pose_trajectory(args.poses_path);
  auto flags = load_frame_flags(args.frame_flags_path);

  const int n_total = static_cast<int>(ts_ns.size());
  const int end_f = (args.end_frame < 0 || args.end_frame >= n_total) ? (n_total - 1) : args.end_frame;
  const int start_f = std::max(0, args.start_frame);
  const int load_begin = std::max(0, start_f - args.map_window);

  const double dt_s = args.dt_ms * 1e-3;
  const Eigen::Matrix3d R_ext = e2::euler_zyx_to_rot(
      args.ext_roll_deg * M_PI / 180.0,
      args.ext_pitch_deg * M_PI / 180.0,
      args.ext_yaw_deg * M_PI / 180.0);

  std::ofstream ofs(args.out_csv);
  if (!ofs) throw std::runtime_error("Failed to open output CSV: " + args.out_csv);
  ofs << "frame_idx,ts_ns,map_pose_source,data_mode,variant,subset_id,m_target,n_input,n_eff,"
         "n_iters,converged,failed,e_roll,e_pitch,e_yaw,t_err_x,t_err_y,t_err_z,t_err_norm,"
         "res_mean,inj_roll,inj_pitch,inj_yaw,is_gt_jump_pm2,is_low_speed,speed_mps\n";
  ofs << std::setprecision(10);

  std::vector<e2::FrameWorldCloud> window;
  window.reserve(args.map_window + 16);
  int next_to_load = load_begin;

  auto load_world_frame = [&](int fidx) -> e2::FrameWorldCloud {
    const std::string bin_path = args.seq_dir + "/ouster/" + std::to_string(ts_ns[fidx]) + ".bin";
    auto raw = e2::load_odyssey_scan(bin_path, args.fcfg);
    Eigen::Matrix3d R_ref;
    Eigen::Vector3d p_ref;
    std::vector<Eigen::Vector3f> wpts;
    e2::deskew_scan(raw, static_cast<double>(ts_ns[fidx]) * 1e-9, dt_s, R_ext, traj,
                    R_ref, p_ref, &wpts, nullptr);
    e2::FrameWorldCloud fw;
    fw.frame_idx = fidx;
    fw.pts = pre_voxelize_frame_earliest(wpts, args.fcfg.filter_size_map);
    return fw;
  };

  std::vector<int> sel_frames;
  for (int k = start_f; k <= end_f; k += args.step) sel_frames.push_back(k);

  int done_cnt = 0;
  for (int k : sel_frames) {
    const int need_begin = std::max(0, k - args.map_window);
    if (next_to_load < need_begin) next_to_load = need_begin;
    const int batch_n = k - next_to_load;
    if (batch_n > 0) {
      std::vector<e2::FrameWorldCloud> batch(batch_n);
      #pragma omp parallel for schedule(dynamic, 1)
      for (int i = 0; i < batch_n; ++i) {
        batch[i] = load_world_frame(next_to_load + i);
      }
      for (auto& fw : batch) window.push_back(std::move(fw));
      next_to_load = k;
    }
    auto erase_end = std::remove_if(window.begin(), window.end(),
                                    [&](const e2::FrameWorldCloud& fw) { return fw.frame_idx < need_begin; });
    window.erase(erase_end, window.end());

    const std::string bin_path = args.seq_dir + "/ouster/" + std::to_string(ts_ns[k]) + ".bin";
    auto raw_k = e2::load_odyssey_scan(bin_path, args.fcfg);
    Eigen::Matrix3d R_ref;
    Eigen::Vector3d p_ref;
    std::vector<e2::BodyPoint> body_raw;
    e2::deskew_scan(raw_k, static_cast<double>(ts_ns[k]) * 1e-9, dt_s, R_ext, traj,
                    R_ref, p_ref, nullptr, &body_raw);

    const bool has_map_tilt = (args.map_tilt_roll_deg != 0.0 || args.map_tilt_pitch_deg != 0.0);
    e2::MapKdTree map_all, map_odd, map_even;
    #pragma omp parallel sections
    {
      #pragma omp section
      {
        auto pts_all = e2::build_voxel_map_earliest(window, args.fcfg.filter_size_map, e2::MapParity::kAll);
        if (has_map_tilt) e2::apply_map_tilt_around(pts_all, p_ref, args.map_tilt_roll_deg, args.map_tilt_pitch_deg);
        map_all.build(pts_all);
      }
      #pragma omp section
      {
        auto pts_odd = e2::build_voxel_map_earliest(window, args.fcfg.filter_size_map, e2::MapParity::kOdd);
        if (has_map_tilt) e2::apply_map_tilt_around(pts_odd, p_ref, args.map_tilt_roll_deg, args.map_tilt_pitch_deg);
        map_odd.build(pts_odd);
      }
      #pragma omp section
      {
        auto pts_even = e2::build_voxel_map_earliest(window, args.fcfg.filter_size_map, e2::MapParity::kEven);
        if (has_map_tilt) e2::apply_map_tilt_around(pts_even, p_ref, args.map_tilt_roll_deg, args.map_tilt_pitch_deg);
        map_even.build(pts_even);
      }
    }
    e2::MapKdTree map_ih1, map_ih2;
    if (args.intra_half_maps) {
      std::vector<e2::MapPoint> pts_ih1, pts_ih2;
      e2::build_intra_half_maps(window, args.fcfg.filter_size_map, args.seed, pts_ih1, pts_ih2);
      if (has_map_tilt) {
        e2::apply_map_tilt_around(pts_ih1, p_ref, args.map_tilt_roll_deg, args.map_tilt_pitch_deg);
        e2::apply_map_tilt_around(pts_ih2, p_ref, args.map_tilt_roll_deg, args.map_tilt_pitch_deg);
      }
      #pragma omp parallel sections
      {
        #pragma omp section
        { map_ih1.build(pts_ih1); }
        #pragma omp section
        { map_ih2.build(pts_ih2); }
      }
    }
    auto body_down = e2::downsample_body_voxel(body_raw, args.fcfg.filter_size_surf);

    Eigen::Vector3d inj_rad = Eigen::Vector3d::Zero();
    std::vector<e2::BodyPoint> active_pts;
    const uint64_t syn_seed = args.seed ^ (static_cast<uint64_t>(k) * 0x517cc1b727220a95ULL);
    if (args.data_mode == "real") {
      active_pts = std::move(body_down);
    } else if (args.data_mode == "ctrl_syn") {
      active_pts = e2::make_ctrl_syn_frame(body_down, R_ref, p_ref, map_all, 0.03, syn_seed);
    } else if (args.data_mode == "ctrl_pos_002") {
      auto syn = e2::make_ctrl_syn_frame(body_down, R_ref, p_ref, map_all, 0.03, syn_seed);
      active_pts = e2::make_ctrl_pos_frame(syn, 0.02, syn_seed ^ 0xABCDEF01ULL, inj_rad);
    } else if (args.data_mode == "ctrl_pos_005") {
      auto syn = e2::make_ctrl_syn_frame(body_down, R_ref, p_ref, map_all, 0.03, syn_seed);
      active_pts = e2::make_ctrl_pos_frame(syn, 0.05, syn_seed ^ 0xABCDEF02ULL, inj_rad);
    } else {
      throw std::runtime_error("Unknown data_mode: " + args.data_mode);
    }

    auto tasks = e2::build_all_subsets(active_pts, args.seed, k, args.intra_half_maps);
    std::vector<e2::SharedPairSpec> st_pairs;
    if (args.shared_translation) {
      st_pairs = e2::build_shared_translation_pairs(active_pts);
    }
    const size_t n_single = tasks.size();
    std::vector<CsvRow> rows(n_single + 2 * st_pairs.size());
    FrameFlag ff;
    auto fit = flags.find(k);
    if (fit != flags.end()) ff = fit->second;

    auto make_row = [&](const std::string& variant, const std::string& subset_id,
                        int m_target, const e2::RegResult& r) -> CsvRow {
      CsvRow row;
      row.frame_idx = k;
      row.ts_ns = ts_ns[k];
      row.map_pose_source = args.map_pose_source;
      row.data_mode = args.data_mode;
      row.variant = variant;
      row.subset_id = subset_id;
      row.m_target = m_target;
      row.n_input = r.n_input;
      row.n_eff = r.n_eff;
      row.n_iters = r.n_iters;
      row.converged = r.converged ? 1 : 0;
      row.failed = r.failed ? 1 : 0;
      row.e_roll = r.e_rot.x();
      row.e_pitch = r.e_rot.y();
      row.e_yaw = r.e_rot.z();
      row.t_err_x = r.t_err.x();
      row.t_err_y = r.t_err.y();
      row.t_err_z = r.t_err.z();
      row.t_err_norm = r.t_err_norm;
      row.res_mean = r.res_mean;
      row.inj_roll = inj_rad.x();
      row.inj_pitch = inj_rad.y();
      row.inj_yaw = inj_rad.z();
      row.is_gt_jump_pm2 = ff.is_gt_jump_pm2;
      row.is_low_speed = ff.is_low_speed;
      row.speed_mps = ff.speed_mps;
      return row;
    };

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ti = 0; ti < static_cast<int>(tasks.size()); ++ti) {
      const auto& task = tasks[ti];
      const e2::MapKdTree* target_map = &map_all;
      if (task.map_parity == e2::MapParity::kOdd) target_map = &map_odd;
      else if (task.map_parity == e2::MapParity::kEven) target_map = &map_even;
      else if (task.map_parity == e2::MapParity::kHalf1) target_map = &map_ih1;
      else if (task.map_parity == e2::MapParity::kHalf2) target_map = &map_ih2;

      e2::RegConfig rcfg;
      rcfg.fixed_assoc = task.fixed_assoc || args.freeze_normals;
      rcfg.s_thresh = task.s_thresh;
      rcfg.corner_filter = args.corner_filter;
      auto r = e2::register_subset(task.pts, R_ref, p_ref, *target_map, rcfg);
      rows[ti] = make_row(task.variant, task.subset_id, task.m_target, r);
    }

    if (!st_pairs.empty()) {
      #pragma omp parallel for schedule(dynamic, 1)
      for (int pi = 0; pi < static_cast<int>(st_pairs.size()); ++pi) {
        const auto& sp = st_pairs[pi];
        e2::RegConfig rcfg;
        rcfg.fixed_assoc = args.freeze_normals;
        rcfg.s_thresh = 0.9f;
        rcfg.corner_filter = args.corner_filter;
        auto [rA, rB] = e2::register_shared_translation(
            sp.pts_A, sp.pts_B, R_ref, p_ref, map_all, rcfg);
        rows[n_single + 2 * pi] = make_row(sp.variant, "A", static_cast<int>(sp.pts_A.size()), rA);
        rows[n_single + 2 * pi + 1] = make_row(sp.variant, "B", static_cast<int>(sp.pts_B.size()), rB);
      }
    }

    for (const auto& r : rows) {
      ofs << r.frame_idx << "," << r.ts_ns << "," << r.map_pose_source << ","
          << r.data_mode << "," << r.variant << "," << r.subset_id << ","
          << r.m_target << "," << r.n_input << "," << r.n_eff << ","
          << r.n_iters << "," << r.converged << "," << r.failed << ","
          << r.e_roll << "," << r.e_pitch << "," << r.e_yaw << ","
          << r.t_err_x << "," << r.t_err_y << "," << r.t_err_z << ","
          << r.t_err_norm << "," << r.res_mean << ","
          << r.inj_roll << "," << r.inj_pitch << "," << r.inj_yaw << ","
          << r.is_gt_jump_pm2 << "," << r.is_low_speed << "," << r.speed_mps << "\n";
    }

    done_cnt++;
    if (done_cnt % 25 == 0 || done_cnt == static_cast<int>(sel_frames.size())) {
      auto now = std::chrono::steady_clock::now();
      double sec = std::chrono::duration<double>(now - t_start).count();
      std::cerr << "[e2_reg_cli] mode=" << args.data_mode
                << " frames=" << done_cnt << "/" << sel_frames.size()
                << " elapsed=" << std::fixed << std::setprecision(1) << sec << "s\n";
    }
  }
  return 0;
}

int run_calibrate(const CliArgs& args) {
  auto t_start = std::chrono::steady_clock::now();
  omp_set_num_threads(args.threads);

  auto ts_ns = e2::load_timestamps_ns(args.timestamps_path);
  auto traj = e2::load_pose_trajectory(args.poses_path);
  const int n_total = static_cast<int>(ts_ns.size());
  const int end_f = (args.end_frame < 0 || args.end_frame >= n_total) ? (n_total - 1) : args.end_frame;
  const int start_f = std::max(0, args.start_frame);
  const int load_begin = std::max(0, start_f - args.map_window);

  std::vector<int> sel_frames;
  for (int k = start_f; k <= end_f; k += args.step) sel_frames.push_back(k);

  const int n_load = end_f - load_begin + 1;
  std::cerr << "[calibrate] Preloading " << n_load << " raw scans (" << load_begin << ".." << end_f << ")...\n";
  std::vector<std::vector<e2::RawPoint>> raw_cache(n_load);
  #pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < n_load; ++i) {
    const int fidx = load_begin + i;
    const std::string bin_path = args.seq_dir + "/ouster/" + std::to_string(ts_ns[fidx]) + ".bin";
    raw_cache[i] = e2::load_odyssey_scan(bin_path, args.fcfg);
  }
  std::cerr << "[calibrate] Preloaded in "
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count()
            << "s. Evaluating grid...\n";

  auto eval_objective = [&](double dt_ms, double r_deg, double p_deg, double y_deg) -> double {
    const double dt_s = dt_ms * 1e-3;
    const Eigen::Matrix3d R_ext = e2::euler_zyx_to_rot(
        r_deg * M_PI / 180.0, p_deg * M_PI / 180.0, y_deg * M_PI / 180.0);

    std::vector<e2::FrameWorldCloud> world_cache(n_load);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < n_load; ++i) {
      const int fidx = load_begin + i;
      Eigen::Matrix3d R_ref;
      Eigen::Vector3d p_ref;
      std::vector<Eigen::Vector3f> wpts;
      e2::deskew_scan(raw_cache[i], static_cast<double>(ts_ns[fidx]) * 1e-9, dt_s, R_ext, traj,
                      R_ref, p_ref, &wpts, nullptr);
      world_cache[i].frame_idx = fidx;
      world_cache[i].pts = pre_voxelize_frame_earliest(wpts, args.fcfg.filter_size_map);
    }

    double sum_res = 0.0;
    int valid_cnt = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+ : sum_res, valid_cnt)
    for (int si = 0; si < static_cast<int>(sel_frames.size()); ++si) {
      const int k = sel_frames[si];
      const int w0 = std::max(load_begin, k - args.map_window);
      std::vector<e2::FrameWorldCloud> sub_win;
      sub_win.reserve(k - w0);
      for (int f = w0; f < k; ++f) {
        sub_win.push_back(world_cache[f - load_begin]);
      }
      auto map_pts = e2::build_voxel_map_earliest(sub_win, args.fcfg.filter_size_map, e2::MapParity::kAll);
      e2::MapKdTree map_tree;
      map_tree.build(map_pts);

      Eigen::Matrix3d R_ref;
      Eigen::Vector3d p_ref;
      std::vector<e2::BodyPoint> body_raw;
      e2::deskew_scan(raw_cache[k - load_begin], static_cast<double>(ts_ns[k]) * 1e-9, dt_s, R_ext, traj,
                      R_ref, p_ref, nullptr, &body_raw);
      auto body_down = e2::downsample_body_voxel(body_raw, args.fcfg.filter_size_surf);

      e2::RegConfig rcfg;
      auto res = e2::register_subset(body_down, R_ref, p_ref, map_tree, rcfg);
      if (res.n_eff > 0 && std::isfinite(res.res_mean)) {
        sum_res += res.res_mean;
        valid_cnt += 1;
      }
    }
    return (valid_cnt > 0) ? (sum_res / valid_cnt) : 1e9;
  };

  std::ofstream ofs(args.out_csv);
  if (!ofs) throw std::runtime_error("Failed to open calibration CSV: " + args.out_csv);
  ofs << "stage,dt_ms,ext_roll_deg,ext_pitch_deg,ext_yaw_deg,mean_res_m\n";
  ofs << std::setprecision(10);

  double best_dt = 0.0;
  double best_r = 0.0;
  double best_p = args.init_pitch_deg;
  double best_y = 0.0;

  double best_val = 1e9;
  for (int dt_i = -20; dt_i <= 20; dt_i += 2) {
    double v = eval_objective(static_cast<double>(dt_i), best_r, best_p, best_y);
    ofs << "dt_grid," << dt_i << "," << best_r << "," << best_p << "," << best_y << "," << v << "\n";
    ofs.flush();
    if (v < best_val) {
      best_val = v;
      best_dt = static_cast<double>(dt_i);
    }
  }
  std::cerr << "[calibrate] dt_grid best: dt=" << best_dt << " ms, mean_res=" << best_val << " m\n";

  for (int pass = 0; pass < args.cal_passes; ++pass) {
    const double p0 = best_p;
    for (int i = -10; i <= 10; ++i) {
      double cand = p0 + 0.05 * i;
      double v = eval_objective(best_dt, best_r, cand, best_y);
      ofs << "cd_p" << pass << "_pitch," << best_dt << "," << best_r << "," << cand << "," << best_y << "," << v << "\n";
      ofs.flush();
      if (v < best_val) { best_val = v; best_p = cand; }
    }
    const double r0 = best_r;
    for (int i = -10; i <= 10; ++i) {
      double cand = r0 + 0.05 * i;
      double v = eval_objective(best_dt, cand, best_p, best_y);
      ofs << "cd_p" << pass << "_roll," << best_dt << "," << cand << "," << best_p << "," << best_y << "," << v << "\n";
      ofs.flush();
      if (v < best_val) { best_val = v; best_r = cand; }
    }
    const double y0 = best_y;
    for (int i = -10; i <= 10; ++i) {
      double cand = y0 + 0.05 * i;
      double v = eval_objective(best_dt, best_r, best_p, cand);
      ofs << "cd_p" << pass << "_yaw," << best_dt << "," << best_r << "," << best_p << "," << cand << "," << v << "\n";
      ofs.flush();
      if (v < best_val) { best_val = v; best_y = cand; }
    }
    std::cerr << "[calibrate] pass " << pass << " best: dt=" << best_dt
              << "ms r=" << best_r << "deg p=" << best_p << "deg y=" << best_y
              << "deg mean_res=" << best_val << "m\n";
  }

  ofs << "best," << best_dt << "," << best_r << "," << best_p << "," << best_y << "," << best_val << "\n";
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    auto args = parse_args(argc, argv);
    if (args.mode == "run") return run_registration(args);
    if (args.mode == "calibrate") return run_calibrate(args);
    throw std::runtime_error("Unknown mode: " + args.mode);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << "\n";
    return 1;
  }
}
