// This is an advanced implementation of the algorithm described in the
// following paper:
//   J. Zhang and S. Singh. LOAM: Lidar Odometry and Mapping in Real-time.
//     Robotics: Science and Systems Conference (RSS). Berkeley, CA, July 2014.

// Modifier: Livox               dev@livoxtech.com

// Copyright 2013, Ji Zhang, Carnegie Mellon University
// Further contributions copyright (c) 2016, Southwest Research Institute
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// 1. Redistributions of source code must retain the above copyright notice,
//    this list of conditions and the following disclaimer.
// 2. Redistributions in binary form must reproduce the above copyright notice,
//    this list of conditions and the following disclaimer in the documentation
//    and/or other materials provided with the distribution.
// 3. Neither the name of the copyright holder nor the names of its
//    contributors may be used to endorse or promote products derived from this
//    software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.
#include <omp.h>
#include <mutex>
#include <math.h>
#include <thread>
#include <array>
#include <fstream>
#include <sstream>
#include <csignal>
#include <unistd.h>
#include <Python.h>
#include <so3_math.h>
#include <ros/ros.h>
#include <Eigen/Core>
#include "IMU_Processing.hpp"
#include "vag_gravity_anchor.hpp"
#include "ie_gravity_obs.hpp"
#include "ie_imu_processing.hpp"
#include "ie_v3_trace.hpp"
#include <ikd-Tree/ikd_Tree.h>
#include "ie_tilt_map_manager.hpp"
VagGravityAnchor vag_anchor;
double vag_last_w_roll = 0.0;
double vag_last_w_pitch = 0.0;
IeGravityObs ie_grav_obs;
IeTiltMapManager atmm_mgr;
double atmm_cur_t_end = 0.0;
double atmm_cur_s_cum = 0.0;
double atmm_gyr_dt_var = 0.0;
double atmm_beta_ds_var = 0.0;
std::vector<double> atmm_pt_w, atmm_pt_dt, atmm_pt_ds;
bool atmm_has_prev_chart_pose = false;
V3D atmm_prev_p_in_cur_chart(Zero3d);
M3D atmm_prev_R_in_cur_chart(Eye3d);
V3D atmm_p_odom_accum(Zero3d);
M3D atmm_R_odom_accum(Eye3d);
esekfom::esekf<state_ie, 14, input_ikfom> kf_ie;
state_ie state_ie_point;
shared_ptr<ImuProcessIE> p_imu_ie(new ImuProcessIE());
bool ie_has_prev_pW = false;
V3D ie_p_W_prev(Zero3d);
double ie_last_ds = 0.0;
#include <nav_msgs/Odometry.h>
#include <nav_msgs/Path.h>
#include <visualization_msgs/Marker.h>
#include <pcl_conversions/pcl_conversions.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>
#include <pcl/filters/voxel_grid.h>
#include <pcl/io/pcd_io.h>
#include <sensor_msgs/PointCloud2.h>
#include <tf/transform_datatypes.h>
#include <tf/transform_broadcaster.h>
#include <geometry_msgs/Vector3.h>
#include <livox_ros_driver/CustomMsg.h>
#include "preprocess.h"
#include <ikd-Tree/ikd_Tree.h>

#define INIT_TIME           (0.1)
#define LASER_POINT_COV     (0.001)
#define MAXN                (720000)
#define PUBFRAME_PERIOD     (20)

/*** Time Log Variables ***/
double kdtree_incremental_time = 0.0, kdtree_search_time = 0.0, kdtree_delete_time = 0.0;
double T1[MAXN], s_plot[MAXN], s_plot2[MAXN], s_plot3[MAXN], s_plot4[MAXN], s_plot5[MAXN], s_plot6[MAXN], s_plot7[MAXN], s_plot8[MAXN], s_plot9[MAXN], s_plot10[MAXN], s_plot11[MAXN];
double match_time = 0, solve_time = 0, solve_const_H_time = 0;
int    kdtree_size_st = 0, kdtree_size_end = 0, add_point_size = 0, kdtree_delete_counter = 0;
double grav_proc_noise = 0.0;
double last_grav_noise_time = -1.0;
string map_stats_file = "";
std::ofstream map_stats_log;
int map_scan_idx = 0;
int last_added_ds = 0;
int last_added_nods = 0;
bool   runtime_pos_log = false, pcd_save_en = false, time_sync_en = false, extrinsic_est_en = true, path_en = true;
/**************************/

float res_last[100000] = {0.0};
float DET_RANGE = 300.0f;
const float MOV_THRESHOLD = 1.5f;
double time_diff_lidar_to_imu = 0.0;

mutex mtx_buffer;
condition_variable sig_buffer;

string root_dir = ROOT_DIR;
string map_file_path, lid_topic, imu_topic;

double res_mean_last = 0.05, total_residual = 0.0;
double last_timestamp_lidar = 0, last_timestamp_imu = -1.0;
double gyr_cov = 0.1, acc_cov = 0.1, b_gyr_cov = 0.0001, b_acc_cov = 0.0001;
double filter_size_corner_min = 0, filter_size_surf_min = 0, filter_size_map_min = 0, fov_deg = 0;
double cube_len = 0, HALF_FOV_COS = 0, FOV_DEG = 0, total_distance = 0, lidar_end_time = 0, first_lidar_time = 0.0;
int    effct_feat_num = 0, time_log_counter = 0, scan_count = 0, publish_count = 0;
int    iterCount = 0, feats_down_size = 0, NUM_MAX_ITERATIONS = 0, laserCloudValidNum = 0, pcd_save_interval = -1, pcd_index = 0;
bool   point_selected_surf[100000] = {0};
bool   lidar_pushed, flg_first_scan = true, flg_exit = false, flg_EKF_inited;
bool   scan_pub_en = false, dense_pub_en = false, scan_body_pub_en = false;
int lidar_type;

vector<vector<int>>  pointSearchInd_surf; 
vector<BoxPointType> cub_needrm;
vector<PointVector>  Nearest_Points; 
vector<double>       extrinT(3, 0.0);
vector<double>       extrinR(9, 0.0);
deque<double>                     time_buffer;
deque<PointCloudXYZI::Ptr>        lidar_buffer;
deque<sensor_msgs::Imu::ConstPtr> imu_buffer;

PointCloudXYZI::Ptr featsFromMap(new PointCloudXYZI());
PointCloudXYZI::Ptr feats_undistort(new PointCloudXYZI());
PointCloudXYZI::Ptr feats_down_body(new PointCloudXYZI());
PointCloudXYZI::Ptr feats_down_world(new PointCloudXYZI());
PointCloudXYZI::Ptr normvec(new PointCloudXYZI(100000, 1));
PointCloudXYZI::Ptr laserCloudOri(new PointCloudXYZI(100000, 1));
PointCloudXYZI::Ptr corr_normvect(new PointCloudXYZI(100000, 1));
PointCloudXYZI::Ptr _featsArray;

pcl::VoxelGrid<PointType> downSizeFilterSurf;
pcl::VoxelGrid<PointType> downSizeFilterMap;

KD_TREE<PointType> ikdtree;

V3F XAxisPoint_body(LIDAR_SP_LEN, 0.0, 0.0);
V3F XAxisPoint_world(LIDAR_SP_LEN, 0.0, 0.0);
V3D euler_cur;
V3D position_last(Zero3d);
V3D Lidar_T_wrt_IMU(Zero3d);
M3D Lidar_R_wrt_IMU(Eye3d);

/*** EKF inputs and output ***/
MeasureGroup Measures;
esekfom::esekf<state_ikfom, 12, input_ikfom> kf;
state_ikfom state_point;
vect3 pos_lid;

nav_msgs::Path path;
nav_msgs::Odometry odomAftMapped;
geometry_msgs::Quaternion geoQuat;
geometry_msgs::PoseStamped msg_body_pose;

shared_ptr<Preprocess> p_pre(new Preprocess());
shared_ptr<ImuProcess> p_imu(new ImuProcess());

void SigHandle(int sig)
{
    flg_exit = true;
    ROS_WARN("catch sig %d", sig);
    sig_buffer.notify_all();
}

inline void dump_lio_state_to_log(FILE *fp)  
{
    V3D rot_ang(Log(state_point.rot.toRotationMatrix()));
    fprintf(fp, "%lf ", Measures.lidar_beg_time - first_lidar_time);
    fprintf(fp, "%lf %lf %lf ", rot_ang(0), rot_ang(1), rot_ang(2));                   // Angle
    fprintf(fp, "%lf %lf %lf ", state_point.pos(0), state_point.pos(1), state_point.pos(2)); // Pos  
    fprintf(fp, "%lf %lf %lf ", 0.0, 0.0, 0.0);                                        // omega  
    fprintf(fp, "%lf %lf %lf ", state_point.vel(0), state_point.vel(1), state_point.vel(2)); // Vel  
    fprintf(fp, "%lf %lf %lf ", 0.0, 0.0, 0.0);                                        // Acc  
    fprintf(fp, "%lf %lf %lf ", state_point.bg(0), state_point.bg(1), state_point.bg(2));    // Bias_g  
    fprintf(fp, "%lf %lf %lf ", state_point.ba(0), state_point.ba(1), state_point.ba(2));    // Bias_a  
    fprintf(fp, "%lf %lf %lf ", state_point.grav[0], state_point.grav[1], state_point.grav[2]); // Bias_a  
    fprintf(fp, "\r\n");  
    fflush(fp);
}

void pointBodyToWorld_ikfom(PointType const * const pi, PointType * const po, state_ikfom &s)
{
    V3D p_body(pi->x, pi->y, pi->z);
    V3D p_global(s.rot * (s.offset_R_L_I*p_body + s.offset_T_L_I) + s.pos);

    po->x = p_global(0);
    po->y = p_global(1);
    po->z = p_global(2);
    po->intensity = pi->intensity;
}


inline void pointBodyToWorld_ie(PointType const * const pi, PointType * const po, const state_ie &s)
{
    V3D p_body(pi->x, pi->y, pi->z);
    V3D p_w = ie_grav_obs.cfg.v3_map_frame_insert
        ? ie_point_to_map(s, p_body)
        : ie_point_to_world(s, p_body);
    po->x = p_w(0);
    po->y = p_w(1);
    po->z = p_w(2);
    po->intensity = pi->intensity;
}

void pointBodyToWorld(PointType const * const pi, PointType * const po)
{
    if (ie_grav_obs.cfg.enable) {
        pointBodyToWorld_ie(pi, po, state_ie_point);
        return;
    }
    V3D p_body(pi->x, pi->y, pi->z);
    V3D p_global(state_point.rot * (state_point.offset_R_L_I*p_body + state_point.offset_T_L_I) + state_point.pos);

    po->x = p_global(0);
    po->y = p_global(1);
    po->z = p_global(2);
    po->intensity = pi->intensity;
}

template<typename T>
void pointBodyToWorld(const Matrix<T, 3, 1> &pi, Matrix<T, 3, 1> &po)
{
    if (ie_grav_obs.cfg.enable) {
        V3D p_body(pi[0], pi[1], pi[2]);
        V3D p_w = ie_grav_obs.cfg.v3_map_frame_insert
            ? ie_point_to_map(state_ie_point, p_body)
            : ie_point_to_world(state_ie_point, p_body);
        po[0] = p_w(0);
        po[1] = p_w(1);
        po[2] = p_w(2);
        return;
    }
    V3D p_body(pi[0], pi[1], pi[2]);
    V3D p_global(state_point.rot * (state_point.offset_R_L_I*p_body + state_point.offset_T_L_I) + state_point.pos);

    po[0] = p_global(0);
    po[1] = p_global(1);
    po[2] = p_global(2);
}

void RGBpointBodyToWorld(PointType const * const pi, PointType * const po)
{
    if (ie_grav_obs.cfg.enable) {
        pointBodyToWorld_ie(pi, po, state_ie_point);
        return;
    }
    V3D p_body(pi->x, pi->y, pi->z);
    V3D p_global(state_point.rot * (state_point.offset_R_L_I*p_body + state_point.offset_T_L_I) + state_point.pos);

    po->x = p_global(0);
    po->y = p_global(1);
    po->z = p_global(2);
    po->intensity = pi->intensity;
}

void RGBpointBodyLidarToIMU(PointType const * const pi, PointType * const po)
{
    V3D p_body_lidar(pi->x, pi->y, pi->z);
    V3D p_body_imu(state_point.offset_R_L_I*p_body_lidar + state_point.offset_T_L_I);

    po->x = p_body_imu(0);
    po->y = p_body_imu(1);
    po->z = p_body_imu(2);
    po->intensity = pi->intensity;
}

void points_cache_collect()
{
    PointVector points_history;
    ikdtree.acquire_removed_points(points_history);
    // for (int i = 0; i < points_history.size(); i++) _featsArray->push_back(points_history[i]);
}

BoxPointType LocalMap_Points;
bool Localmap_Initialized = false;
void lasermap_fov_segment()
{
    cub_needrm.clear();
    kdtree_delete_counter = 0;
    kdtree_delete_time = 0.0;    
    pointBodyToWorld(XAxisPoint_body, XAxisPoint_world);
    V3D pos_LiD = pos_lid;
    if (!Localmap_Initialized){
        for (int i = 0; i < 3; i++){
            LocalMap_Points.vertex_min[i] = pos_LiD(i) - cube_len / 2.0;
            LocalMap_Points.vertex_max[i] = pos_LiD(i) + cube_len / 2.0;
        }
        Localmap_Initialized = true;
        return;
    }
    float dist_to_map_edge[3][2];
    bool need_move = false;
    for (int i = 0; i < 3; i++){
        dist_to_map_edge[i][0] = fabs(pos_LiD(i) - LocalMap_Points.vertex_min[i]);
        dist_to_map_edge[i][1] = fabs(pos_LiD(i) - LocalMap_Points.vertex_max[i]);
        if (dist_to_map_edge[i][0] <= MOV_THRESHOLD * DET_RANGE || dist_to_map_edge[i][1] <= MOV_THRESHOLD * DET_RANGE) need_move = true;
    }
    if (!need_move) return;
    BoxPointType New_LocalMap_Points, tmp_boxpoints;
    New_LocalMap_Points = LocalMap_Points;
    float mov_dist = max((cube_len - 2.0 * MOV_THRESHOLD * DET_RANGE) * 0.5 * 0.9, double(DET_RANGE * (MOV_THRESHOLD -1)));
    for (int i = 0; i < 3; i++){
        tmp_boxpoints = LocalMap_Points;
        if (dist_to_map_edge[i][0] <= MOV_THRESHOLD * DET_RANGE){
            New_LocalMap_Points.vertex_max[i] -= mov_dist;
            New_LocalMap_Points.vertex_min[i] -= mov_dist;
            tmp_boxpoints.vertex_min[i] = LocalMap_Points.vertex_max[i] - mov_dist;
            cub_needrm.push_back(tmp_boxpoints);
        } else if (dist_to_map_edge[i][1] <= MOV_THRESHOLD * DET_RANGE){
            New_LocalMap_Points.vertex_max[i] += mov_dist;
            New_LocalMap_Points.vertex_min[i] += mov_dist;
            tmp_boxpoints.vertex_max[i] = LocalMap_Points.vertex_min[i] + mov_dist;
            cub_needrm.push_back(tmp_boxpoints);
        }
    }
    LocalMap_Points = New_LocalMap_Points;

    points_cache_collect();
    double delete_begin = omp_get_wtime();
    if(cub_needrm.size() > 0) kdtree_delete_counter = ikdtree.Delete_Point_Boxes(cub_needrm);
    kdtree_delete_time = omp_get_wtime() - delete_begin;
}

void standard_pcl_cbk(const sensor_msgs::PointCloud2::ConstPtr &msg) 
{
    mtx_buffer.lock();
    scan_count ++;
    double preprocess_start_time = omp_get_wtime();
    if (msg->header.stamp.toSec() < last_timestamp_lidar)
    {
        ROS_ERROR("lidar loop back, clear buffer");
        lidar_buffer.clear();
    }

    PointCloudXYZI::Ptr  ptr(new PointCloudXYZI());
    p_pre->process(msg, ptr);
    lidar_buffer.push_back(ptr);
    time_buffer.push_back(msg->header.stamp.toSec());
    last_timestamp_lidar = msg->header.stamp.toSec();
    s_plot11[scan_count] = omp_get_wtime() - preprocess_start_time;
    mtx_buffer.unlock();
    sig_buffer.notify_all();
}

double timediff_lidar_wrt_imu = 0.0;
bool   timediff_set_flg = false;
void livox_pcl_cbk(const livox_ros_driver::CustomMsg::ConstPtr &msg) 
{
    mtx_buffer.lock();
    double preprocess_start_time = omp_get_wtime();
    scan_count ++;
    if (msg->header.stamp.toSec() < last_timestamp_lidar)
    {
        ROS_ERROR("lidar loop back, clear buffer");
        lidar_buffer.clear();
    }
    last_timestamp_lidar = msg->header.stamp.toSec();
    
    if (!time_sync_en && abs(last_timestamp_imu - last_timestamp_lidar) > 10.0 && !imu_buffer.empty() && !lidar_buffer.empty() )
    {
        printf("IMU and LiDAR not Synced, IMU time: %lf, lidar header time: %lf \n",last_timestamp_imu, last_timestamp_lidar);
    }

    if (time_sync_en && !timediff_set_flg && abs(last_timestamp_lidar - last_timestamp_imu) > 1 && !imu_buffer.empty())
    {
        timediff_set_flg = true;
        timediff_lidar_wrt_imu = last_timestamp_lidar + 0.1 - last_timestamp_imu;
        printf("Self sync IMU and LiDAR, time diff is %.10lf \n", timediff_lidar_wrt_imu);
    }

    PointCloudXYZI::Ptr  ptr(new PointCloudXYZI());
    p_pre->process(msg, ptr);
    lidar_buffer.push_back(ptr);
    time_buffer.push_back(last_timestamp_lidar);
    
    s_plot11[scan_count] = omp_get_wtime() - preprocess_start_time;
    mtx_buffer.unlock();
    sig_buffer.notify_all();
}

void imu_cbk(const sensor_msgs::Imu::ConstPtr &msg_in) 
{
    publish_count ++;
    // cout<<"IMU got at: "<<msg_in->header.stamp.toSec()<<endl;
    sensor_msgs::Imu::Ptr msg(new sensor_msgs::Imu(*msg_in));

    msg->header.stamp = ros::Time().fromSec(msg_in->header.stamp.toSec() - time_diff_lidar_to_imu);
    if (abs(timediff_lidar_wrt_imu) > 0.1 && time_sync_en)
    {
        msg->header.stamp = \
        ros::Time().fromSec(timediff_lidar_wrt_imu + msg_in->header.stamp.toSec());
    }

    double timestamp = msg->header.stamp.toSec();

    mtx_buffer.lock();

    if (timestamp < last_timestamp_imu)
    {
        ROS_WARN("imu loop back, clear buffer");
        imu_buffer.clear();
    }

    last_timestamp_imu = timestamp;

    imu_buffer.push_back(msg);
    mtx_buffer.unlock();
    sig_buffer.notify_all();
}

double lidar_mean_scantime = 0.0;
int    scan_num = 0;
bool sync_packages(MeasureGroup &meas)
{
    if (lidar_buffer.empty() || imu_buffer.empty()) {
        return false;
    }

    /*** push a lidar scan ***/
    if(!lidar_pushed)
    {
        meas.lidar = lidar_buffer.front();
        meas.lidar_beg_time = time_buffer.front();


        if (meas.lidar->points.size() <= 1) // time too little
        {
            lidar_end_time = meas.lidar_beg_time + lidar_mean_scantime;
            ROS_WARN("Too few input point cloud!\n");
        }
        else if (meas.lidar->points.back().curvature / double(1000) < 0.5 * lidar_mean_scantime)
        {
            lidar_end_time = meas.lidar_beg_time + lidar_mean_scantime;
        }
        else
        {
            scan_num ++;
            lidar_end_time = meas.lidar_beg_time + meas.lidar->points.back().curvature / double(1000);
            lidar_mean_scantime += (meas.lidar->points.back().curvature / double(1000) - lidar_mean_scantime) / scan_num;
        }
        if(lidar_type == MARSIM)
            lidar_end_time = meas.lidar_beg_time;

        meas.lidar_end_time = lidar_end_time;

        lidar_pushed = true;
    }

    if (last_timestamp_imu < lidar_end_time)
    {
        return false;
    }

    /*** push imu data, and pop from imu buffer ***/
    double imu_time = imu_buffer.front()->header.stamp.toSec();
    meas.imu.clear();
    while ((!imu_buffer.empty()) && (imu_time < lidar_end_time))
    {
        imu_time = imu_buffer.front()->header.stamp.toSec();
        if(imu_time > lidar_end_time) break;
        meas.imu.push_back(imu_buffer.front());
        imu_buffer.pop_front();
    }

    lidar_buffer.pop_front();
    time_buffer.pop_front();
    lidar_pushed = false;
    return true;
}

int process_increments = 0;
void map_incremental()
{
    PointVector PointToAdd;
    PointVector PointNoNeedDownsample;
    PointToAdd.reserve(feats_down_size);
    PointNoNeedDownsample.reserve(feats_down_size);
    for (int i = 0; i < feats_down_size; i++)
    {
        /* transform to world frame */
        if (ie_grav_obs.cfg.enable && ie_grav_obs.cfg.v3_atmm) {
            atmm_mgr.tagPointForInsert(&(feats_down_body->points[i]), &(feats_down_world->points[i]), state_ie_point);
            for (auto &pn : Nearest_Points[i]) {
                atmm_mgr.deformPoint(pn);
            }
        } else {
            pointBodyToWorld(&(feats_down_body->points[i]), &(feats_down_world->points[i]));
            feats_down_world->points[i].normal_x = static_cast<float>(map_scan_idx);
        }
        /* decide if need add to map */
        if (!Nearest_Points[i].empty() && flg_EKF_inited)
        {
            const PointVector &points_near = Nearest_Points[i];
            bool need_add = true;
            BoxPointType Box_of_Point;
            PointType downsample_result, mid_point; 
            mid_point.x = floor(feats_down_world->points[i].x/filter_size_map_min)*filter_size_map_min + 0.5 * filter_size_map_min;
            mid_point.y = floor(feats_down_world->points[i].y/filter_size_map_min)*filter_size_map_min + 0.5 * filter_size_map_min;
            mid_point.z = floor(feats_down_world->points[i].z/filter_size_map_min)*filter_size_map_min + 0.5 * filter_size_map_min;
            float dist  = calc_dist(feats_down_world->points[i],mid_point);
            if (fabs(points_near[0].x - mid_point.x) > 0.5 * filter_size_map_min && fabs(points_near[0].y - mid_point.y) > 0.5 * filter_size_map_min && fabs(points_near[0].z - mid_point.z) > 0.5 * filter_size_map_min){
                PointNoNeedDownsample.push_back(feats_down_world->points[i]);
                continue;
            }
            for (int readd_i = 0; readd_i < NUM_MATCH_POINTS; readd_i ++)
            {
                if (points_near.size() < NUM_MATCH_POINTS) break;
                if (calc_dist(points_near[readd_i], mid_point) < dist)
                {
                    need_add = false;
                    break;
                }
            }
            if (need_add) PointToAdd.push_back(feats_down_world->points[i]);
        }
        else
        {
            PointToAdd.push_back(feats_down_world->points[i]);
        }
    }

    double st_time = omp_get_wtime();
    last_added_ds = ikdtree.Add_Points(PointToAdd, true);
    last_added_nods = ikdtree.Add_Points(PointNoNeedDownsample, false);
    add_point_size = last_added_ds + last_added_nods;
    kdtree_incremental_time = omp_get_wtime() - st_time;
}

PointCloudXYZI::Ptr pcl_wait_pub(new PointCloudXYZI(500000, 1));
PointCloudXYZI::Ptr pcl_wait_save(new PointCloudXYZI());
void publish_frame_world(const ros::Publisher & pubLaserCloudFull)
{
    if(scan_pub_en)
    {
        PointCloudXYZI::Ptr laserCloudFullRes(dense_pub_en ? feats_undistort : feats_down_body);
        int size = laserCloudFullRes->points.size();
        PointCloudXYZI::Ptr laserCloudWorld( \
                        new PointCloudXYZI(size, 1));

        for (int i = 0; i < size; i++)
        {
            RGBpointBodyToWorld(&laserCloudFullRes->points[i], \
                                &laserCloudWorld->points[i]);
        }

        sensor_msgs::PointCloud2 laserCloudmsg;
        pcl::toROSMsg(*laserCloudWorld, laserCloudmsg);
        laserCloudmsg.header.stamp = ros::Time().fromSec(lidar_end_time);
        laserCloudmsg.header.frame_id = "camera_init";
        pubLaserCloudFull.publish(laserCloudmsg);
        publish_count -= PUBFRAME_PERIOD;
    }

    /**************** save map ****************/
    /* 1. make sure you have enough memories
    /* 2. noted that pcd save will influence the real-time performences **/
    if (pcd_save_en)
    {
        int size = feats_undistort->points.size();
        PointCloudXYZI::Ptr laserCloudWorld( \
                        new PointCloudXYZI(size, 1));

        for (int i = 0; i < size; i++)
        {
            RGBpointBodyToWorld(&feats_undistort->points[i], \
                                &laserCloudWorld->points[i]);
        }
        *pcl_wait_save += *laserCloudWorld;

        static int scan_wait_num = 0;
        scan_wait_num ++;
        if (pcl_wait_save->size() > 0 && pcd_save_interval > 0  && scan_wait_num >= pcd_save_interval)
        {
            pcd_index ++;
            string all_points_dir(string(string(ROOT_DIR) + "PCD/scans_") + to_string(pcd_index) + string(".pcd"));
            pcl::PCDWriter pcd_writer;
            cout << "current scan saved to /PCD/" << all_points_dir << endl;
            pcd_writer.writeBinary(all_points_dir, *pcl_wait_save);
            pcl_wait_save->clear();
            scan_wait_num = 0;
        }
    }
}

void publish_frame_body(const ros::Publisher & pubLaserCloudFull_body)
{
    int size = feats_undistort->points.size();
    PointCloudXYZI::Ptr laserCloudIMUBody(new PointCloudXYZI(size, 1));

    for (int i = 0; i < size; i++)
    {
        RGBpointBodyLidarToIMU(&feats_undistort->points[i], \
                            &laserCloudIMUBody->points[i]);
    }

    sensor_msgs::PointCloud2 laserCloudmsg;
    pcl::toROSMsg(*laserCloudIMUBody, laserCloudmsg);
    laserCloudmsg.header.stamp = ros::Time().fromSec(lidar_end_time);
    laserCloudmsg.header.frame_id = "body";
    pubLaserCloudFull_body.publish(laserCloudmsg);
    publish_count -= PUBFRAME_PERIOD;
}

void publish_effect_world(const ros::Publisher & pubLaserCloudEffect)
{
    PointCloudXYZI::Ptr laserCloudWorld( \
                    new PointCloudXYZI(effct_feat_num, 1));
    for (int i = 0; i < effct_feat_num; i++)
    {
        RGBpointBodyToWorld(&laserCloudOri->points[i], \
                            &laserCloudWorld->points[i]);
    }
    sensor_msgs::PointCloud2 laserCloudFullRes3;
    pcl::toROSMsg(*laserCloudWorld, laserCloudFullRes3);
    laserCloudFullRes3.header.stamp = ros::Time().fromSec(lidar_end_time);
    laserCloudFullRes3.header.frame_id = "camera_init";
    pubLaserCloudEffect.publish(laserCloudFullRes3);
}

void publish_map(const ros::Publisher & pubLaserCloudMap)
{
    sensor_msgs::PointCloud2 laserCloudMap;
    pcl::toROSMsg(*featsFromMap, laserCloudMap);
    laserCloudMap.header.stamp = ros::Time().fromSec(lidar_end_time);
    laserCloudMap.header.frame_id = "camera_init";
    pubLaserCloudMap.publish(laserCloudMap);
}

template<typename T>
void set_posestamp(T & out)
{
    if (ie_grav_obs.cfg.enable) {
        out.pose.position.x = state_ie_point.pos[0];
        out.pose.position.y = state_ie_point.pos[1];
        out.pose.position.z = state_ie_point.pos[2];
    } else {
        out.pose.position.x = state_point.pos(0);
        out.pose.position.y = state_point.pos(1);
        out.pose.position.z = state_point.pos(2);
    }
    out.pose.orientation.x = geoQuat.x;
    out.pose.orientation.y = geoQuat.y;
    out.pose.orientation.z = geoQuat.z;
    out.pose.orientation.w = geoQuat.w;
    
}

void publish_odometry(const ros::Publisher & pubOdomAftMapped)
{
    odomAftMapped.header.frame_id = "camera_init";
    odomAftMapped.child_frame_id = "body";
    odomAftMapped.header.stamp = ros::Time().fromSec(lidar_end_time);// ros::Time().fromSec(lidar_end_time);
    set_posestamp(odomAftMapped.pose);
    pubOdomAftMapped.publish(odomAftMapped);
    Eigen::Matrix<double, 6, 6> P = ie_grav_obs.cfg.enable
        ? Eigen::Matrix<double, 6, 6>(kf_ie.get_P().template block<6, 6>(0, 0))
        : Eigen::Matrix<double, 6, 6>(kf.get_P().template block<6, 6>(0, 0));
    for (int i = 0; i < 6; i ++)
    {
        int k = i < 3 ? i + 3 : i - 3;
        odomAftMapped.pose.covariance[i*6 + 0] = P(k, 3);
        odomAftMapped.pose.covariance[i*6 + 1] = P(k, 4);
        odomAftMapped.pose.covariance[i*6 + 2] = P(k, 5);
        odomAftMapped.pose.covariance[i*6 + 3] = P(k, 0);
        odomAftMapped.pose.covariance[i*6 + 4] = P(k, 1);
        odomAftMapped.pose.covariance[i*6 + 5] = P(k, 2);
    }

    static tf::TransformBroadcaster br;
    tf::Transform                   transform;
    tf::Quaternion                  q;
    transform.setOrigin(tf::Vector3(odomAftMapped.pose.pose.position.x, \
                                    odomAftMapped.pose.pose.position.y, \
                                    odomAftMapped.pose.pose.position.z));
    q.setW(odomAftMapped.pose.pose.orientation.w);
    q.setX(odomAftMapped.pose.pose.orientation.x);
    q.setY(odomAftMapped.pose.pose.orientation.y);
    q.setZ(odomAftMapped.pose.pose.orientation.z);
    transform.setRotation( q );
    br.sendTransform( tf::StampedTransform( transform, odomAftMapped.header.stamp, "camera_init", "body" ) );
}

void publish_path(const ros::Publisher pubPath)
{
    set_posestamp(msg_body_pose);
    msg_body_pose.header.stamp = ros::Time().fromSec(lidar_end_time);
    msg_body_pose.header.frame_id = "camera_init";

    /*** if path is too large, the rvis will crash ***/
    static int jjj = 0;
    jjj++;
    if (jjj % 10 == 0) 
    {
        path.poses.push_back(msg_body_pose);
        pubPath.publish(path);
    }
}


#include <iomanip>
#include <cstdlib>
std::ofstream covariance_log;
int covariance_callbacks=0;
void covariance_state(const state_ikfom &s) {
    for(int j=0;j<3;j++) covariance_log << "," << s.pos[j];
    for(int j=0;j<4;j++) covariance_log << "," << s.rot.coeffs()[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.vel[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.bg[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.ba[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.grav[j];
    for(int j=0;j<4;j++) covariance_log << "," << s.offset_R_L_I.coeffs()[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.offset_T_L_I[j];
}

void h_share_model(state_ikfom &s, esekfom::dyn_share_datastruct<double> &ekfom_data)
{
    ++covariance_callbacks;
    double match_start = omp_get_wtime();
    laserCloudOri->clear(); 
    corr_normvect->clear(); 
    total_residual = 0.0; 

    /** closest surface search and residual computation **/
    #ifdef MP_EN
        omp_set_num_threads(MP_PROC_NUM);
        #pragma omp parallel for
    #endif
    for (int i = 0; i < feats_down_size; i++)
    {
        PointType &point_body  = feats_down_body->points[i]; 
        PointType &point_world = feats_down_world->points[i]; 

        /* transform to world frame */
        V3D p_body(point_body.x, point_body.y, point_body.z);
        V3D p_global(s.rot * (s.offset_R_L_I*p_body + s.offset_T_L_I) + s.pos);
        point_world.x = p_global(0);
        point_world.y = p_global(1);
        point_world.z = p_global(2);
        point_world.intensity = point_body.intensity;

        vector<float> pointSearchSqDis(NUM_MATCH_POINTS);

        auto &points_near = Nearest_Points[i];

        if (ekfom_data.converge)
        {
            /** Find the closest surfaces in the map **/
            ikdtree.Nearest_Search(point_world, NUM_MATCH_POINTS, points_near, pointSearchSqDis);
            point_selected_surf[i] = points_near.size() < NUM_MATCH_POINTS ? false : pointSearchSqDis[NUM_MATCH_POINTS - 1] > 5 ? false : true;
        }

        if (!point_selected_surf[i]) continue;

        VF(4) pabcd;
        point_selected_surf[i] = false;
        if (esti_plane(pabcd, points_near, 0.1f))
        {
            float pd2 = pabcd(0) * point_world.x + pabcd(1) * point_world.y + pabcd(2) * point_world.z + pabcd(3);
            float s = 1 - 0.9 * fabs(pd2) / sqrt(p_body.norm());

            if (s > 0.9)
            {
                point_selected_surf[i] = true;
                normvec->points[i].x = pabcd(0);
                normvec->points[i].y = pabcd(1);
                normvec->points[i].z = pabcd(2);
                normvec->points[i].intensity = pd2;
                res_last[i] = abs(pd2);
            }
        }
    }
    
    effct_feat_num = 0;

    for (int i = 0; i < feats_down_size; i++)
    {
        if (point_selected_surf[i])
        {
            laserCloudOri->points[effct_feat_num] = feats_down_body->points[i];
            corr_normvect->points[effct_feat_num] = normvec->points[i];
            total_residual += res_last[i];
            effct_feat_num ++;
        }
    }

    if (effct_feat_num < 1)
    {
        ekfom_data.valid = false;
        ROS_WARN("No Effective Points! \n");
        return;
    }

    res_mean_last = total_residual / effct_feat_num;
    match_time  += omp_get_wtime() - match_start;
    double solve_start_  = omp_get_wtime();
    
    /*** Computation of Measuremnt Jacobian matrix H and measurents vector ***/
    const int vag_extra_rows = (vag_anchor.cfg.enable && vag_anchor.cfg.grav_factor_enable && vag_anchor.isReady()) ? 3 : 0;
    ekfom_data.h_x = MatrixXd::Zero(effct_feat_num + vag_extra_rows, 12); //23
    ekfom_data.h.resize(effct_feat_num + vag_extra_rows);
    double vag_info_roll_sum = 0.0, vag_info_pitch_sum = 0.0;

    for (int i = 0; i < effct_feat_num; i++)
    {
        const PointType &laser_p  = laserCloudOri->points[i];
        V3D point_this_be(laser_p.x, laser_p.y, laser_p.z);
        M3D point_be_crossmat;
        point_be_crossmat << SKEW_SYM_MATRX(point_this_be);
        V3D point_this = s.offset_R_L_I * point_this_be + s.offset_T_L_I;
        M3D point_crossmat;
        point_crossmat<<SKEW_SYM_MATRX(point_this);

        /*** get the normal vector of closest surface/corner ***/
        const PointType &norm_p = corr_normvect->points[i];
        V3D norm_vec(norm_p.x, norm_p.y, norm_p.z);

        /*** calculate the Measuremnt Jacobian matrix H ***/
        V3D C(s.rot.conjugate() *norm_vec);
        V3D A(point_crossmat * C);
        if (extrinsic_est_en)
        {
            V3D B(point_be_crossmat * s.offset_R_L_I.conjugate() * C); //s.rot.conjugate()*norm_vec);
            ekfom_data.h_x.block<1, 12>(i,0) << norm_p.x, norm_p.y, norm_p.z, VEC_FROM_ARRAY(A), VEC_FROM_ARRAY(B), VEC_FROM_ARRAY(C);
        }
        else
        {
            ekfom_data.h_x.block<1, 12>(i,0) << norm_p.x, norm_p.y, norm_p.z, VEC_FROM_ARRAY(A), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0;
        }

        vag_info_roll_sum += A(0) * A(0);
        vag_info_pitch_sum += A(1) * A(1);

        /*** Measuremnt: distance to the closest surface/corner ***/
        ekfom_data.h(i) = -norm_p.intensity;
    }
    if (vag_extra_rows == 3)
    {
        // Per-axis dimensionless information normalization:
        // Row 0 of [u_pred]_x constrains pitch (theta_y); Row 1 constrains roll (theta_x); Row 2 is small cross-term.
        double gate = vag_anchor.currentGate();
        double w_pitch = std::sqrt(std::max(1e-10, vag_anchor.cfg.grav_weight_ratio * vag_info_pitch_sum * gate));
        double w_roll  = std::sqrt(std::max(1e-10, vag_anchor.cfg.grav_weight_ratio * vag_info_roll_sum * gate));
        vag_last_w_roll = w_roll;
        vag_last_w_pitch = w_pitch;
        double w_z     = 0.5 * (w_pitch + w_roll);
        V3D u_pred = s.rot.conjugate() * vag_anchor.uWRef();
        V3D res_g = u_pred - vag_anchor.uBMeas();
        M3D H_theta;
        H_theta << SKEW_SYM_MATRX(u_pred);
        Eigen::DiagonalMatrix<double, 3> W(w_pitch, w_roll, w_z);
        ekfom_data.h_x.block<3, 3>(effct_feat_num, 3) = W * H_theta;
        ekfom_data.h.segment<3>(effct_feat_num) = -(W * res_g);
    }
    solve_time += omp_get_wtime() - solve_start_;
}

void covariance_state_ie(const state_ie &s, const V3D &p_out) {
    for(int j=0;j<3;j++) covariance_log << "," << p_out[j];
    for(int j=0;j<4;j++) covariance_log << "," << s.rot.coeffs()[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.vel[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.bg[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.ba[j];
    // Constant gravity g_w = (0, 0, -G_m_s2) in gravity-aligned world frame W
    covariance_log << "," << 0.0 << "," << 0.0 << "," << (-ie_grav_obs.cfg.g_mag);
    for(int j=0;j<4;j++) covariance_log << "," << s.offset_R_L_I.coeffs()[j];
    for(int j=0;j<3;j++) covariance_log << "," << s.offset_T_L_I[j];
}

void h_share_model_ie(state_ie &s, esekfom::dyn_share_datastruct<double> &ekfom_data)
{
    ++covariance_callbacks;
    double match_start = omp_get_wtime();
    laserCloudOri->clear();
    corr_normvect->clear();
    total_residual = 0.0;

    const M3D R_rot = s.rot.toRotationMatrix();
    const M3D R_th = ie_R_theta(s.theta);
    const M3D R_map_body = R_th.transpose() * R_rot;
    const V3D t_M(s.pos[0], s.pos[1], s.pos[2]);
    const bool use_atmm = ie_grav_obs.cfg.v3_atmm && !atmm_mgr.empty();
    if (use_atmm && ekfom_data.converge) {
        atmm_pt_w.assign(feats_down_size, 0.0);
        atmm_pt_dt.assign(feats_down_size, 0.0);
        atmm_pt_ds.assign(feats_down_size, 0.0);
    }

    #ifdef MP_EN
        omp_set_num_threads(MP_PROC_NUM);
        #pragma omp parallel for
    #endif
    for (int i = 0; i < feats_down_size; i++)
    {
        PointType &point_body  = feats_down_body->points[i];
        PointType &point_world = feats_down_world->points[i];

        V3D p_body(point_body.x, point_body.y, point_body.z);
        V3D p_I = s.offset_R_L_I * p_body + s.offset_T_L_I;
        V3D q_m = R_map_body * p_I;
        V3D p_m = t_M + q_m;
        point_world.x = p_m(0);
        point_world.y = p_m(1);
        point_world.z = p_m(2);
        point_world.intensity = point_body.intensity;

        vector<float> pointSearchSqDis(NUM_MATCH_POINTS);
        auto &points_near = Nearest_Points[i];

        if (ekfom_data.converge)
        {
            ikdtree.Nearest_Search(point_world, NUM_MATCH_POINTS, points_near, pointSearchSqDis);
            if (use_atmm && points_near.size() >= NUM_MATCH_POINTS) {
                float max_sq = 0.0f;
                for (int j = 0; j < NUM_MATCH_POINTS; ++j) {
                    atmm_mgr.deformPoint(points_near[j]);
                    const float dx = points_near[j].x - point_world.x;
                    const float dy = points_near[j].y - point_world.y;
                    const float dz = points_near[j].z - point_world.z;
                    const float d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 > max_sq) max_sq = d2;
                }
                point_selected_surf[i] = (max_sq <= 5.0f);
            } else {
                point_selected_surf[i] = points_near.size() < NUM_MATCH_POINTS ? false : pointSearchSqDis[NUM_MATCH_POINTS - 1] > 5 ? false : true;
            }
        }

        if (!point_selected_surf[i]) continue;

        VF(4) pabcd;
        point_selected_surf[i] = false;
        if (esti_plane(pabcd, points_near, 0.1f))
        {
            float pd2 = pabcd(0) * point_world.x + pabcd(1) * point_world.y + pabcd(2) * point_world.z + pabcd(3);
            float score = 1.0f - 0.9f * fabs(pd2) / sqrt(p_body.norm());
            if (score > 0.9f)
            {
                point_selected_surf[i] = true;
                normvec->points[i].x = pabcd(0);
                normvec->points[i].y = pabcd(1);
                normvec->points[i].z = pabcd(2);
                normvec->points[i].intensity = pd2;
                res_last[i] = abs(pd2);
                if (use_atmm && ekfom_data.converge) {
                    const V3D n_m(pabcd(0), pabcd(1), pabcd(2));
                    const V3D c_vec = q_m.cross(n_m);
                    const double w_tilt = c_vec(0) * c_vec(0) + c_vec(1) * c_vec(1);
                    double dt_sum = 0.0, ds_sum = 0.0;
                    for (int j = 0; j < NUM_MATCH_POINTS; ++j) {
                        double dt_j = 0.1, ds_j = 0.0;
                        atmm_mgr.getEpochAge(static_cast<int>(std::lround(points_near[j].normal_x)),
                                             atmm_cur_t_end, atmm_cur_s_cum, dt_j, ds_j);
                        dt_sum += dt_j;
                        ds_sum += ds_j;
                    }
                    atmm_pt_w[i] = w_tilt;
                    atmm_pt_dt[i] = dt_sum / static_cast<double>(NUM_MATCH_POINTS);
                    atmm_pt_ds[i] = ds_sum / static_cast<double>(NUM_MATCH_POINTS);
                }
            }
        }
    }

    if (use_atmm && ekfom_data.converge) {
        double sw = 0.0, sw_dt = 0.0, sw_ds = 0.0;
        for (int i = 0; i < feats_down_size; ++i) {
            if (point_selected_surf[i] && atmm_pt_w[i] > 0.0) {
                sw += atmm_pt_w[i];
                sw_dt += atmm_pt_w[i] * atmm_pt_dt[i];
                sw_ds += atmm_pt_w[i] * atmm_pt_ds[i];
            }
        }
        if (sw > 1e-12) {
            atmm_mgr.setProvenanceAges(sw_dt / sw, sw_ds / sw);
        }
        const double d2r = M_PI / 180.0;
        atmm_gyr_dt_var = ie_grav_obs.cfg.gyr_cov * atmm_mgr.provDtAge();
        atmm_beta_ds_var = ie_grav_obs.cfg.q_theta_deg2_per_m * d2r * d2r * atmm_mgr.provDsAge();
    }

    effct_feat_num = 0;
    for (int i = 0; i < feats_down_size; i++)
    {
        if (point_selected_surf[i])
        {
            laserCloudOri->points[effct_feat_num] = feats_down_body->points[i];
            corr_normvect->points[effct_feat_num] = normvec->points[i];
            total_residual += res_last[i];
            effct_feat_num++;
        }
    }

    if (effct_feat_num < 1)
    {
        ekfom_data.valid = false;
        ROS_WARN("No Effective Points! \n");
        return;
    }

    res_mean_last = total_residual / effct_feat_num;
    match_time += omp_get_wtime() - match_start;
    double solve_start_ = omp_get_wtime();

    // IE-v2 (FINAL3.1 §2.1): Point-to-plane ONLY in IESKF; B2 gravity runs sequentially after convergence.
    ekfom_data.h_x = MatrixXd::Zero(effct_feat_num, 25);
    ekfom_data.h.resize(effct_feat_num);

    for (int i = 0; i < effct_feat_num; i++)
    {
        const PointType &laser_p = laserCloudOri->points[i];
        const PointType &norm_p  = corr_normvect->points[i];
        V3D p_L(laser_p.x, laser_p.y, laser_p.z);
        V3D n_M(norm_p.x, norm_p.y, norm_p.z);
        ekfom_data.h_x.row(i) = ie_point_plane_jac(s, p_L, n_M, extrinsic_est_en, ie_grav_obs.cfg.no_theta);
        ekfom_data.h(i) = -norm_p.intensity;
    }

    solve_time += omp_get_wtime() - solve_start_;
}

int main(int argc, char** argv)
{
    ros::init(argc, argv, "laserMapping");
    ros::NodeHandle nh;

    nh.param<bool>("publish/path_en",path_en, true);
    nh.param<bool>("publish/scan_publish_en",scan_pub_en, true);
    nh.param<bool>("publish/dense_publish_en",dense_pub_en, true);
    nh.param<bool>("publish/scan_bodyframe_pub_en",scan_body_pub_en, true);
    nh.param<int>("max_iteration",NUM_MAX_ITERATIONS,4);
    nh.param<string>("map_file_path",map_file_path,"");
    nh.param<string>("common/lid_topic",lid_topic,"/livox/lidar");
    nh.param<string>("common/imu_topic", imu_topic,"/livox/imu");
    nh.param<bool>("common/time_sync_en", time_sync_en, false);
    nh.param<double>("common/time_offset_lidar_to_imu", time_diff_lidar_to_imu, 0.0);
    nh.param<double>("filter_size_corner",filter_size_corner_min,0.5);
    nh.param<double>("filter_size_surf",filter_size_surf_min,0.5);
    nh.param<double>("filter_size_map",filter_size_map_min,0.5);
    nh.param<double>("cube_side_length",cube_len,200);
    nh.param<float>("mapping/det_range",DET_RANGE,300.f);
    nh.param<double>("mapping/fov_degree",fov_deg,180);
    nh.param<double>("mapping/gyr_cov",gyr_cov,0.1);
    nh.param<double>("mapping/acc_cov",acc_cov,0.1);
    nh.param<double>("mapping/b_gyr_cov",b_gyr_cov,0.0001);
    nh.param<double>("mapping/b_acc_cov",b_acc_cov,0.0001);
    nh.param<double>("preprocess/blind", p_pre->blind, 0.01);
    nh.param<double>("preprocess/max_range", p_pre->max_range, 150.0);
    nh.param<double>("preprocess/cone_delta_deg", p_pre->cone_delta_deg, 0.0);
    nh.param<double>("mapping/grav_proc_noise", grav_proc_noise, 0.0);
    nh.param<string>("mapping/map_stats_file", map_stats_file, "");
    nh.param<int>("preprocess/lidar_type", lidar_type, AVIA);
    nh.param<int>("preprocess/scan_line", p_pre->N_SCANS, 16);
    nh.param<int>("preprocess/timestamp_unit", p_pre->time_unit, US);
    nh.param<int>("preprocess/scan_rate", p_pre->SCAN_RATE, 10);
    nh.param<int>("point_filter_num", p_pre->point_filter_num, 2);
    nh.param<bool>("feature_extract_enable", p_pre->feature_enabled, false);
    nh.param<bool>("runtime_pos_log_enable", runtime_pos_log, 0);
    nh.param<bool>("mapping/extrinsic_est_en", extrinsic_est_en, true);
    nh.param<bool>("vag/enable", vag_anchor.cfg.enable, false);
    nh.param<bool>("vag/lock_gravity", vag_anchor.cfg.lock_gravity, true);
    nh.param<bool>("vag/grav_factor_enable", vag_anchor.cfg.grav_factor_enable, true);
    nh.param<bool>("vag/vel_comp_enable", vag_anchor.cfg.vel_comp_enable, true);
    nh.param<bool>("vag/lock_ba", vag_anchor.cfg.lock_ba, false);
    nh.param<bool>("vag/auto_bias_enable", vag_anchor.cfg.auto_bias_enable, false);
    nh.param<double>("vag/auto_bias_prior", vag_anchor.cfg.auto_bias_prior, 1.5);
    nh.param<double>("vag/auto_bias_max_norm", vag_anchor.cfg.auto_bias_max_norm, 0.45);
    nh.param<double>("vag/ba_max_norm", vag_anchor.cfg.ba_max_norm, 0.0);
    nh.param<double>("vag/gyro_comp_alpha", vag_anchor.cfg.gyro_comp_alpha, 0.08);
    nh.param<double>("vag/norm_gate_sigma", vag_anchor.cfg.norm_gate_sigma, 0.5);
    nh.param<double>("vag/grav_weight_ratio", vag_anchor.cfg.grav_weight_ratio, 0.02);
    nh.param<double>("vag/const_pitch_deg", vag_anchor.cfg.const_pitch_deg, 0.0);
    nh.param<double>("vag/const_roll_deg", vag_anchor.cfg.const_roll_deg, 0.0);
    int raw_vel_window = 5;
    nh.param<int>("vag/vel_window", raw_vel_window, 5);
    vag_anchor.cfg.vel_window = raw_vel_window;
    const int eff_vel_window = vag_anchor.effectiveVelWindow();
    if (raw_vel_window != eff_vel_window) {
        ROS_WARN("[VAG] Invalid vag/vel_window=%d, using %d", raw_vel_window, eff_vel_window);
        vag_anchor.cfg.vel_window = eff_vel_window;
    }
    std::string raw_vel_source = "posterior";
    nh.param<std::string>("vag/vel_source", raw_vel_source, "posterior");
    if (raw_vel_source != "posterior" && raw_vel_source != "exog_csv") {
        ROS_WARN("[VAG] Invalid vag/vel_source='%s', falling back to posterior", raw_vel_source.c_str());
        raw_vel_source = "posterior";
    }
    vag_anchor.cfg.vel_source = raw_vel_source;
    nh.param<std::string>("vag/vel_exog_file", vag_anchor.cfg.vel_exog_file, "");
    int raw_extra_delay = 0;
    nh.param<int>("vag/extra_delay_scans", raw_extra_delay, 0);
    vag_anchor.cfg.extra_delay_scans = raw_extra_delay;
    const int eff_extra_delay = vag_anchor.effectiveExtraDelayScans();
    if (raw_extra_delay != eff_extra_delay) {
        ROS_WARN("[VAG] Invalid vag/extra_delay_scans=%d, clamping to %d", raw_extra_delay, eff_extra_delay);
        vag_anchor.cfg.extra_delay_scans = eff_extra_delay;
    }
    nh.param<std::string>("vag/diag_log_file", vag_anchor.cfg.diag_log_file, "");
    nh.param<bool>("vag/matched_kernel", vag_anchor.cfg.matched_kernel, false);
    nh.param<bool>("vag/init_from_meas", vag_anchor.cfg.init_from_meas, false);
    nh.param<double>("vag/init_meas_T", vag_anchor.cfg.init_meas_T, 5.0);
    vag_anchor.reset();
    if (vag_anchor.cfg.enable && vag_anchor.isExogVelSource()) {
        if (!vag_anchor.loadExogVelocityCsv(vag_anchor.cfg.vel_exog_file)) {
            ROS_WARN("[VAG] Failed to load vag/vel_exog_file='%s' (loaded=%zu); exog velocities unavailable",
                     vag_anchor.cfg.vel_exog_file.c_str(), vag_anchor.exogVelocitySize());
        }
    }
    if (vag_anchor.cfg.enable && !vag_anchor.cfg.diag_log_file.empty()) {
        if (!vag_anchor.openDiagLog()) {
            ROS_WARN("[VAG] Failed to open vag/diag_log_file='%s'", vag_anchor.cfg.diag_log_file.c_str());
        }
    }
    if (vag_anchor.cfg.enable) {
        ROS_INFO("[VAG] Enabled: lock_g=%d grav_factor=%d vel_comp=%d lock_ba=%d ba_max=%.3f alpha=%.3f gate_sig=%.3f w_ratio=%.4f pitch_comp=%.3f roll_comp=%.3f vel_win=%d vel_src=%s delay=%d exog_n=%zu diag_log=%d matched_k=%d init_meas=%d init_T=%.2f",
                 vag_anchor.cfg.lock_gravity, vag_anchor.cfg.grav_factor_enable, vag_anchor.cfg.vel_comp_enable,
                 vag_anchor.cfg.lock_ba, vag_anchor.cfg.ba_max_norm, vag_anchor.cfg.gyro_comp_alpha,
                 vag_anchor.cfg.norm_gate_sigma, vag_anchor.cfg.grav_weight_ratio,
                 vag_anchor.cfg.const_pitch_deg, vag_anchor.cfg.const_roll_deg,
                 vag_anchor.effectiveVelWindow(),
                 vag_anchor.cfg.vel_source.c_str(),
                 vag_anchor.effectiveExtraDelayScans(),
                 vag_anchor.exogVelocitySize(),
                 vag_anchor.cfg.diag_log_file.empty() ? 0 : 1,
                 vag_anchor.cfg.matched_kernel ? 1 : 0,
                 vag_anchor.cfg.init_from_meas ? 1 : 0,
                 vag_anchor.cfg.init_meas_T);
    }
    nh.param<bool>("ie/enable", ie_grav_obs.cfg.enable, false);
    if (ie_grav_obs.cfg.enable) {
        const char * const kRemovedIeParams[] = {
            "ie/grav_start_T",
            "ie/ba_freeze_T",
            "ie/init_relevel",
            "ie/init_relevel_T",
            "ie/init_static_disp_m",
            "ie/init_static_vel_mps",
            "ie/init_static_gyr_deg_s",
            "ie/init_sigma_theta_deg",
            "ie/init_sigma_bg_static_dph",
            "ie/init_sigma_bg_dynamic_dph",
            "ie/init_sigma_bg_dph",
            "ie/map_level",
            "ie/map_level_L0",
            "ie/gamma_k",
            "ie/gamma_c",
            "ie/gamma_tau",
            "ie/init_gate_bg_dph",
            "ie/init_gate_phi_deg",
            "ie/init_sigma_bg_gate_dph",
            "ie/init_sigma_phi_gate_deg",
            "ie/theta_freeze",
            "ie/q_theta_floor",
        };
        for (const char *pname : kRemovedIeParams) {
            if (nh.hasParam(pname)) {
                ROS_FATAL("[IE-v2] Removed parameter '%s' is set; aborting.", pname);
                return 1;
            }
        }
        if (!nh.hasParam("ie/latitude_deg") ||
            !nh.getParam("ie/latitude_deg", ie_grav_obs.cfg.latitude_deg) ||
            !std::isfinite(ie_grav_obs.cfg.latitude_deg) ||
            std::fabs(ie_grav_obs.cfg.latitude_deg) > 90.0) {
            ROS_FATAL("[IE-v2] Required parameter 'ie/latitude_deg' is missing or invalid; aborting.");
            return 1;
        }
        ie_set_latitude_deg(ie_grav_obs.cfg.latitude_deg);

        if (nh.hasParam("ie/warm_bg_rad_s")) {
            std::vector<double> wbg;
            if (!nh.getParam("ie/warm_bg_rad_s", wbg)) {
                ROS_FATAL("[IE-v2] Invalid parameter 'ie/warm_bg_rad_s'; aborting.");
                return 1;
            }
            if (!wbg.empty()) {
                if (wbg.size() != 3 ||
                    !std::isfinite(wbg[0]) || !std::isfinite(wbg[1]) || !std::isfinite(wbg[2])) {
                    ROS_FATAL("[IE-v2] Parameter 'ie/warm_bg_rad_s' must have 3 finite elements; aborting.");
                    return 1;
                }
                ie_grav_obs.cfg.has_warm_bg = true;
                ie_grav_obs.cfg.warm_bg_rad_s = Eigen::Vector3d(wbg[0], wbg[1], wbg[2]);
            }
        }
        nh.param<double>("ie/warm_sigma_dph", ie_grav_obs.cfg.warm_sigma_dph, 15.0);
        nh.param<bool>("ie/cold_start", ie_grav_obs.cfg.cold_start, false);
    }
    nh.param<bool>("ie/no_theta", ie_grav_obs.cfg.no_theta, false);
    nh.param<int>("ie/vel_window", ie_grav_obs.cfg.vel_window, 7);
    nh.param<double>("ie/norm_gate_sigma", ie_grav_obs.cfg.norm_gate_sigma, 0.6);
    nh.param<double>("ie/sigma_vsm_deg", ie_grav_obs.cfg.sigma_vsm_deg, 0.3182);
    nh.param<double>("ie/sigma_gz", ie_grav_obs.cfg.sigma_gz, 0.30);
    nh.param<double>("ie/q_theta_deg2_per_m", ie_grav_obs.cfg.q_theta_deg2_per_m, 0.0025);
    nh.param<double>("ie/v_static_thresh", ie_grav_obs.cfg.v_static_thresh, 0.05);
    nh.param<double>("ie/gyr_cov", ie_grav_obs.cfg.gyr_cov, 1.9039e-9);
    nh.param<double>("ie/acc_cov", ie_grav_obs.cfg.acc_cov, 0.25);
    nh.param<double>("ie/b_gyr_cov_xy", ie_grav_obs.cfg.b_gyr_cov_xy, 1.4e-12);
    nh.param<double>("ie/b_gyr_cov_z", ie_grav_obs.cfg.b_gyr_cov_z, 3.92e-14);
    nh.param<double>("ie/b_acc_cov", ie_grav_obs.cfg.b_acc_cov, 3.208e-9);
    nh.param<double>("ie/init_sigma_common_deg", ie_grav_obs.cfg.init_sigma_common_deg, 3.0);
    nh.param<double>("ie/init_sigma_rot_xy_deg", ie_grav_obs.cfg.init_sigma_rot_xy_deg, 0.1);
    nh.param<double>("ie/init_sigma_ba_mg", ie_grav_obs.cfg.init_sigma_ba_mg, 0.51);
    nh.param<std::string>("ie/diag_log_file", ie_grav_obs.cfg.diag_log_file, "");
    nh.param<std::string>("ie/v3_variant", ie_grav_obs.cfg.v3_variant, "none");
    ie_grav_obs.cfg.v3_tilt_mode = 0;
    ie_grav_obs.cfg.v3_map_frame_insert = false;
    ie_grav_obs.cfg.v3_write_trans = false;
    ie_grav_obs.cfg.v3_no_q_theta = false;
    ie_grav_obs.cfg.v3_atmm = false;
    if (ie_grav_obs.cfg.v3_variant == "none") {
        // default bit-exact IE-v2
    } else if (ie_grav_obs.cfg.v3_variant == "C2") {
        ie_grav_obs.cfg.v3_tilt_mode = 1;
    } else if (ie_grav_obs.cfg.v3_variant == "F1") {
        ie_grav_obs.cfg.v3_map_frame_insert = true;
    } else if (ie_grav_obs.cfg.v3_variant == "F2") {
        ie_grav_obs.cfg.v3_tilt_mode = 2;
    } else if (ie_grav_obs.cfg.v3_variant == "F1F2") {
        ie_grav_obs.cfg.v3_tilt_mode = 2;
        ie_grav_obs.cfg.v3_map_frame_insert = true;
    } else if (ie_grav_obs.cfg.v3_variant == "F4a") {
        ie_grav_obs.cfg.v3_write_trans = true;
        ie_grav_obs.cfg.v3_no_q_theta = false;
    } else if (ie_grav_obs.cfg.v3_variant == "F4b") {
        ie_grav_obs.cfg.v3_write_trans = true;
        ie_grav_obs.cfg.v3_no_q_theta = true;
    } else if (ie_grav_obs.cfg.v3_variant == "ATMM") {
        ie_grav_obs.cfg.v3_atmm = true;
        ie_grav_obs.cfg.v3_tilt_mode = 3;
        ie_grav_obs.cfg.v3_no_q_theta = true;
    } else {
        ROS_FATAL("[IE-v3] Unknown ie/v3_variant '%s' (allowed: none|C2|F1|F2|F1F2|F4a|F4b|ATMM); aborting.",
                  ie_grav_obs.cfg.v3_variant.c_str());
        return 1;
    }
    if (ie_grav_obs.cfg.enable) {
        ROS_INFO("[IE-v3] v3_variant=%s (tilt_mode=%d, map_frame_insert=%d, write_trans=%d, no_q_theta=%d)",
                 ie_grav_obs.cfg.v3_variant.c_str(),
                 ie_grav_obs.cfg.v3_tilt_mode,
                 ie_grav_obs.cfg.v3_map_frame_insert ? 1 : 0,
                 ie_grav_obs.cfg.v3_write_trans ? 1 : 0,
                 ie_grav_obs.cfg.v3_no_q_theta ? 1 : 0);
    }
    ie_grav_obs.reset();
    if (ie_grav_obs.cfg.enable) {
        if (!ie_grav_obs.cfg.diag_log_file.empty() && !ie_grav_obs.openDiagLog()) {
            ROS_WARN("[IE-v2] Failed to open ie/diag_log_file='%s'", ie_grav_obs.cfg.diag_log_file.c_str());
        }
    }
    std::ofstream f4_alpha_log;
    bool f4_has_saved_post = false;
    int f4_last_write_scan_idx = -1;
    state_ie f4_saved_x_post;
    Eigen::Matrix<double, 25, 25> f4_saved_P_post = Eigen::Matrix<double, 25, 25>::Zero();
    if (ie_grav_obs.cfg.enable && ie_grav_obs.cfg.v3_write_trans && !ie_grav_obs.cfg.diag_log_file.empty()) {
        std::string diag_p = ie_grav_obs.cfg.diag_log_file;
        std::size_t slash = diag_p.find_last_of('/');
        std::string alpha_p = (slash != std::string::npos) ? (diag_p.substr(0, slash + 1) + "ie_alpha.csv") : "ie_alpha.csv";
        f4_alpha_log.open(alpha_p, std::ios::out | std::ios::trunc);
        if (f4_alpha_log.is_open()) {
            f4_alpha_log << "t_end,elapsed_s,v_norm,alpha_w,alpha_unif,cnt_valid,add_ds,add_nods,"
                         << "reg_pre,W_pre,P_DD_pre,C_phi_omega_pre,"
                         << "dphi_prop_x,dphi_prop_y,dphi_lid_x,dphi_lid_y,dth_lid_x,dth_lid_y,"
                         << "dphi_b2_x,dphi_b2_y,dth_b2_x,dth_b2_y,dth_write_x,dth_write_y,"
                         << "th_pre_x,th_pre_y,th_post_x,th_post_y\n";
            f4_alpha_log << std::setprecision(12);
        }
    }
    if (ie_grav_obs.cfg.enable) {
        ROS_INFO("[IE-v2] Enabled: lat=%.3fdeg no_theta=%d cold=%d warm=%d(sig=%.1fdph) W=%d sigma_vsm=%.4fdeg q_th=%.4e deg2/m gyr=%.3e acc=%.3e bg_xy=%.3e bg_z=%.3e ba=%.3e sc=%.2fdeg srot=%.2fdeg sba=%.3fmg",
                 ie_grav_obs.cfg.latitude_deg,
                 ie_grav_obs.cfg.no_theta ? 1 : 0,
                 ie_grav_obs.cfg.cold_start ? 1 : 0,
                 ie_grav_obs.cfg.has_warm_bg ? 1 : 0, ie_grav_obs.cfg.warm_sigma_dph,
                 ie_grav_obs.effectiveVelWindow(), ie_grav_obs.cfg.sigma_vsm_deg,
                 ie_grav_obs.cfg.q_theta_deg2_per_m,
                 ie_grav_obs.cfg.gyr_cov, ie_grav_obs.cfg.acc_cov,
                 ie_grav_obs.cfg.b_gyr_cov_xy, ie_grav_obs.cfg.b_gyr_cov_z,
                 ie_grav_obs.cfg.b_acc_cov,
                 ie_grav_obs.cfg.init_sigma_common_deg, ie_grav_obs.cfg.init_sigma_rot_xy_deg,
                 ie_grav_obs.cfg.init_sigma_ba_mg);
    }
    nh.param<bool>("pcd_save/pcd_save_en", pcd_save_en, false);
    nh.param<int>("pcd_save/interval", pcd_save_interval, -1);
    nh.param<vector<double>>("mapping/extrinsic_T", extrinT, vector<double>());
    nh.param<vector<double>>("mapping/extrinsic_R", extrinR, vector<double>());

    p_pre->lidar_type = lidar_type;
    cout<<"p_pre->lidar_type "<<p_pre->lidar_type<<endl;
    ROS_INFO("[FASTLIO_PARAMS] filter_size_surf=%.4f filter_size_map=%.4f cube_side_length=%.1f det_range=%.1f blind=%.2f max_range=%.2f cone_delta_deg=%.4f grav_proc_noise=%.3e map_stats_file=%s",
             filter_size_surf_min, filter_size_map_min, cube_len, DET_RANGE,
             p_pre->blind, p_pre->max_range, p_pre->cone_delta_deg,
             grav_proc_noise, map_stats_file.empty() ? "<off>" : map_stats_file.c_str());
    if (!map_stats_file.empty()) {
        map_stats_log.open(map_stats_file);
        if (map_stats_log.is_open()) {
            map_stats_log << "lidar_end_time,feats_down_size,n_match,added_ds,added_nods,validnum,L_eff_rms,age_hist\n";
            map_stats_log.flush();
        } else {
            ROS_WARN("[F3] Failed to open map_stats_file: %s", map_stats_file.c_str());
        }
    }
    
    path.header.stamp    = ros::Time::now();
    path.header.frame_id ="camera_init";

    /*** variables definition ***/
    int effect_feat_num = 0, frame_num = 0;
    double deltaT, deltaR, aver_time_consu = 0, aver_time_icp = 0, aver_time_match = 0, aver_time_incre = 0, aver_time_solve = 0, aver_time_const_H_time = 0;
    bool flg_EKF_converged, EKF_stop_flg = 0;
    
    FOV_DEG = (fov_deg + 10.0) > 179.9 ? 179.9 : (fov_deg + 10.0);
    HALF_FOV_COS = cos((FOV_DEG) * 0.5 * PI_M / 180.0);

    _featsArray.reset(new PointCloudXYZI());

    memset(point_selected_surf, true, sizeof(point_selected_surf));
    memset(res_last, -1000.0f, sizeof(res_last));
    downSizeFilterSurf.setLeafSize(filter_size_surf_min, filter_size_surf_min, filter_size_surf_min);
    downSizeFilterMap.setLeafSize(filter_size_map_min, filter_size_map_min, filter_size_map_min);
    memset(point_selected_surf, true, sizeof(point_selected_surf));
    memset(res_last, -1000.0f, sizeof(res_last));

    Lidar_T_wrt_IMU<<VEC_FROM_ARRAY(extrinT);
    Lidar_R_wrt_IMU<<MAT_FROM_ARRAY(extrinR);
    p_imu->set_extrinsic(Lidar_T_wrt_IMU, Lidar_R_wrt_IMU);
    p_imu->set_gyr_cov(V3D(gyr_cov, gyr_cov, gyr_cov));
    p_imu->set_acc_cov(V3D(acc_cov, acc_cov, acc_cov));
    p_imu->set_gyr_bias_cov(V3D(b_gyr_cov, b_gyr_cov, b_gyr_cov));
    p_imu->set_acc_bias_cov(V3D(b_acc_cov, b_acc_cov, b_acc_cov));
    p_imu->lidar_type = lidar_type;
    if (!ie_grav_obs.cfg.enable && nh.hasParam("imu/warm_bg")) {
        std::vector<double> imu_warm_bg;
        if (!nh.getParam("imu/warm_bg", imu_warm_bg)) {
            ROS_FATAL("[FAST_LIO] Invalid parameter 'imu/warm_bg'; aborting.");
            return 1;
        }
        if (!imu_warm_bg.empty()) {
            if (imu_warm_bg.size() != 3 ||
                !std::isfinite(imu_warm_bg[0]) || !std::isfinite(imu_warm_bg[1]) || !std::isfinite(imu_warm_bg[2])) {
                ROS_FATAL("[FAST_LIO] Parameter 'imu/warm_bg' must have 3 finite elements; aborting.");
                return 1;
            }
            p_imu->set_warm_bg(V3D(imu_warm_bg[0], imu_warm_bg[1], imu_warm_bg[2]));
            ROS_INFO("[FAST_LIO] Warm-start gyro bias enabled (imu/warm_bg): [%.6e, %.6e, %.6e] rad/s",
                     imu_warm_bg[0], imu_warm_bg[1], imu_warm_bg[2]);
        }
    }
    double epsi[23] = {0.001};
    fill(epsi, epsi+23, 0.001);
    kf.init_dyn_share(get_f, df_dx, df_dw, h_share_model, NUM_MAX_ITERATIONS, epsi);
    if (ie_grav_obs.cfg.enable) {
        p_imu_ie->set_config(ie_grav_obs.cfg);
        p_imu_ie->set_extrinsic(Lidar_T_wrt_IMU, Lidar_R_wrt_IMU);
        p_imu_ie->lidar_type = lidar_type;
        double epsi_ie[25] = {0.001};
        fill(epsi_ie, epsi_ie+25, 0.001);
        kf_ie.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, h_share_model_ie, NUM_MAX_ITERATIONS, epsi_ie);
    }

    /*** debug record ***/
    FILE *fp;
    string pos_log_dir = root_dir + "/Log/pos_log.txt";
    fp = fopen(pos_log_dir.c_str(),"w");

    const char *covariance_path = std::getenv("FAST_COVARIANCE_LOG");
    if(covariance_path) { covariance_log.open(covariance_path); covariance_log << std::setprecision(17);
        std::ofstream effective(std::string(covariance_path)+".effective.csv"); effective << std::setprecision(17)
          << b_acc_cov << "," << b_gyr_cov << "," << p_imu->cov_bias_acc[0] << "," << p_imu->cov_bias_acc[1] << "," << p_imu->cov_bias_acc[2]
          << "," << p_imu->cov_bias_gyr[0] << "," << p_imu->cov_bias_gyr[1] << "," << p_imu->cov_bias_gyr[2];
    }
    ofstream fout_pre, fout_out, fout_dbg;
    fout_pre.open(DEBUG_FILE_DIR("mat_pre.txt"),ios::out);
    fout_out.open(DEBUG_FILE_DIR("mat_out.txt"),ios::out);
    fout_dbg.open(DEBUG_FILE_DIR("dbg.txt"),ios::out);
    if (fout_pre && fout_out)
        cout << "~~~~"<<ROOT_DIR<<" file opened" << endl;
    else
        cout << "~~~~"<<ROOT_DIR<<" doesn't exist" << endl;

    /*** ROS subscribe initialization ***/
    ros::Subscriber sub_pcl = p_pre->lidar_type == AVIA ? \
        nh.subscribe(lid_topic, 200000, livox_pcl_cbk) : \
        nh.subscribe(lid_topic, 200000, standard_pcl_cbk);
    ros::Subscriber sub_imu = nh.subscribe(imu_topic, 200000, imu_cbk);
    ros::Publisher pubLaserCloudFull = nh.advertise<sensor_msgs::PointCloud2>
            ("/cloud_registered", 100000);
    ros::Publisher pubLaserCloudFull_body = nh.advertise<sensor_msgs::PointCloud2>
            ("/cloud_registered_body", 100000);
    ros::Publisher pubLaserCloudEffect = nh.advertise<sensor_msgs::PointCloud2>
            ("/cloud_effected", 100000);
    ros::Publisher pubLaserCloudMap = nh.advertise<sensor_msgs::PointCloud2>
            ("/Laser_map", 100000);
    ros::Publisher pubOdomAftMapped = nh.advertise<nav_msgs::Odometry> 
            ("/Odometry", 100000);
    ros::Publisher pubPath          = nh.advertise<nav_msgs::Path> 
            ("/path", 100000);
//------------------------------------------------------------------------------------------------------
    signal(SIGINT, SigHandle);
    ros::Rate rate(5000);
    bool status = ros::ok();
    while (status)
    {
        if (flg_exit) break;
        ros::spinOnce();
        if(sync_packages(Measures)) 
        {
            if (flg_first_scan)
            {
                first_lidar_time = Measures.lidar_beg_time;
                p_imu->first_lidar_time = first_lidar_time;
                if (ie_grav_obs.cfg.enable) {
                    p_imu_ie->first_lidar_time = first_lidar_time;
                    ie_grav_obs.setStartTime(first_lidar_time);
                }
                flg_first_scan = false;
                continue;
            }

            double t0,t1,t2,t3,t4,t5,match_start, solve_start, svd_time;

            match_time = 0;
            kdtree_search_time = 0.0;
            solve_time = 0;
            solve_const_H_time = 0;
            svd_time   = 0;
            t0 = omp_get_wtime();

            M3D ie_R_W_start = M3D::Identity();
            M3D ie_trace_R_pre_static = M3D::Identity();
            Eigen::Vector2d ie_trace_th_pre_static = Eigen::Vector2d::Zero();
            sensor_msgs::ImuConstPtr f4_prev_last_imu;
            double f4_prev_last_lidar_end_time = 0.0;
            bool f4_did_step = false;
            double f4_alpha_w = 0.0, f4_alpha_unif = 0.0, f4_v_norm = 0.0;
            int f4_cnt_valid = 0;
            double f4_reg_pre = 0.0, f4_W_pre = 0.0, f4_P_DD_pre = 0.0, f4_C_po_pre = 0.0;
            Eigen::Vector2d f4_dphi_prop = Eigen::Vector2d::Zero();
            Eigen::Vector2d f4_dphi_lid = Eigen::Vector2d::Zero();
            Eigen::Vector2d f4_dth_lid = Eigen::Vector2d::Zero();
            Eigen::Vector2d f4_dphi_b2 = Eigen::Vector2d::Zero();
            Eigen::Vector2d f4_dth_b2 = Eigen::Vector2d::Zero();
            Eigen::Vector2d f4_dth_write = Eigen::Vector2d::Zero();
            Eigen::Vector2d f4_th_pre = Eigen::Vector2d::Zero();
            Eigen::Vector2d f4_th_post = Eigen::Vector2d::Zero();
            if (ie_grav_obs.cfg.enable) {
                static int ie_trace_frame_idx = 0;
                static double ie_trace_prev_t = -1.0;
                iev3_trace::begin_frame(ie_trace_frame_idx++, Measures.lidar_end_time, Measures.lidar_end_time - first_lidar_time);
                state_ie x_pre_prop_tr;
                Eigen::Matrix<double, 25, 25> P_pre_prop_tr;
                if (iev3_trace::is_active()) {
                    x_pre_prop_tr = kf_ie.get_x();
                    P_pre_prop_tr = kf_ie.get_P();
                }
                if (ie_grav_obs.cfg.v3_write_trans) {
                    f4_prev_last_imu = p_imu_ie->last_imu();
                    f4_prev_last_lidar_end_time = p_imu_ie->last_lidar_end_time();
                }
                ie_R_W_start = kf_ie.get_x().rot.toRotationMatrix();
                p_imu_ie->Process(Measures, kf_ie, feats_undistort);
                state_ie_point = kf_ie.get_x();
                if (iev3_trace::is_active()) {
                    const double dt_f = (ie_trace_prev_t > 0.0) ? (Measures.lidar_end_time - ie_trace_prev_t) : 0.0;
                    iev3_trace::log_prop(
                        static_cast<int>(Measures.imu.size()), dt_f,
                        x_pre_prop_tr.rot.toRotationMatrix(),
                        Eigen::Vector2d(x_pre_prop_tr.theta[0], x_pre_prop_tr.theta[1]),
                        P_pre_prop_tr,
                        state_ie_point.rot.toRotationMatrix(),
                        Eigen::Vector2d(state_ie_point.theta[0], state_ie_point.theta[1]),
                        kf_ie.get_P(),
                        V3D(state_ie_point.bg[0], state_ie_point.bg[1], state_ie_point.bg[2]),
                        Eigen::Vector2d(state_ie_point.w_E[0], state_ie_point.w_E[1]),
                        V3D(state_ie_point.ba[0], state_ie_point.ba[1], state_ie_point.ba[2]),
                        V3D(state_ie_point.vel[0], state_ie_point.vel[1], state_ie_point.vel[2]),
                        V3D(state_ie_point.pos[0], state_ie_point.pos[1], state_ie_point.pos[2]));
                }
                ie_trace_prev_t = Measures.lidar_end_time;
                pos_lid = ie_grav_obs.cfg.v3_map_frame_insert
                    ? V3D(state_ie_point.pos + ie_R_theta(state_ie_point.theta).transpose() * (state_ie_point.rot * state_ie_point.offset_T_L_I))
                    : V3D(state_ie_point.pos + state_ie_point.rot * state_ie_point.offset_T_L_I);
            } else {
                p_imu->Process(Measures, kf, feats_undistort);
                state_point = kf.get_x();
                pos_lid = state_point.pos + state_point.rot * state_point.offset_T_L_I;
            }

            if (feats_undistort->empty() || (feats_undistort == NULL))
            {
                ROS_WARN("No point, skip this scan!\n");
                continue;
            }

            flg_EKF_inited = (Measures.lidar_beg_time - first_lidar_time) < INIT_TIME ? \
                            false : true;
            /*** Segment the map in lidar FOV ***/
            lasermap_fov_segment();

            /*** downsample the feature points in a scan ***/
            downSizeFilterSurf.setInputCloud(feats_undistort);
            downSizeFilterSurf.filter(*feats_down_body);
            t1 = omp_get_wtime();
            feats_down_size = feats_down_body->points.size();
            /*** initialize the map kdtree ***/
            if(ikdtree.Root_Node == nullptr)
            {
                if(feats_down_size > 5)
                {
                    ikdtree.set_downsample_param(filter_size_map_min);
                    feats_down_world->resize(feats_down_size);
                    if (ie_grav_obs.cfg.enable && ie_grav_obs.cfg.v3_atmm) {
                        atmm_mgr.initFirstEpoch(
                            Measures.lidar_end_time,
                            V3D(state_ie_point.pos[0], state_ie_point.pos[1], state_ie_point.pos[2]),
                            state_ie_point.rot.toRotationMatrix(),
                            V3D(state_ie_point.bg[0], state_ie_point.bg[1], state_ie_point.bg[2]),
                            Eigen::Vector2d(state_ie_point.w_E[0], state_ie_point.w_E[1]),
                            ie_grav_obs.cfg,
                            p_imu_ie->is_static_confirmed(),
                            p_imu_ie->static_var_sens_used());
                        for(int i = 0; i < feats_down_size; i++) {
                            atmm_mgr.tagPointForInsert(&(feats_down_body->points[i]), &(feats_down_world->points[i]), state_ie_point);
                        }
                        atmm_prev_p_in_cur_chart = V3D(state_ie_point.pos[0], state_ie_point.pos[1], state_ie_point.pos[2]);
                        atmm_prev_R_in_cur_chart = Eigen::Quaterniond(state_ie_point.rot.toRotationMatrix()).normalized().toRotationMatrix();
                        atmm_has_prev_chart_pose = true;
                    } else {
                        for(int i = 0; i < feats_down_size; i++)
                        {
                            pointBodyToWorld(&(feats_down_body->points[i]), &(feats_down_world->points[i]));
                            feats_down_world->points[i].normal_x = static_cast<float>(map_scan_idx);
                        }
                    }
                    ikdtree.Build(feats_down_world->points);
                    if (ie_grav_obs.cfg.enable && ie_grav_obs.cfg.v3_write_trans) {
                        f4_saved_x_post = kf_ie.get_x();
                        f4_saved_P_post = kf_ie.get_P();
                        f4_last_write_scan_idx = map_scan_idx;
                        f4_has_saved_post = true;
                    }
                    map_scan_idx++;
                }
                continue;
            }
            int featsFromMapNum = ikdtree.validnum();
            kdtree_size_st = ikdtree.size();
            
            // cout<<"[ mapping ]: In num: "<<feats_undistort->points.size()<<" downsamp "<<feats_down_size<<" Map num: "<<featsFromMapNum<<"effect num:"<<effct_feat_num<<endl;

            /*** ICP and iterated Kalman filter update ***/
            if (feats_down_size < 5)
            {
                f4_has_saved_post = false;
                ROS_WARN("No point, skip this scan!\n");
                continue;
            }
            
            normvec->resize(feats_down_size);
            feats_down_world->resize(feats_down_size);

            V3D ext_euler = ie_grav_obs.cfg.enable ? SO3ToEuler(state_ie_point.offset_R_L_I) : SO3ToEuler(state_point.offset_R_L_I);
            if (!ie_grav_obs.cfg.enable) {
                fout_pre<<setw(20)<<Measures.lidar_beg_time - first_lidar_time<<" "<<euler_cur.transpose()<<" "<< state_point.pos.transpose()<<" "<<ext_euler.transpose() << " "<<state_point.offset_T_L_I.transpose()<< " " << state_point.vel.transpose() \
                <<" "<<state_point.bg.transpose()<<" "<<state_point.ba.transpose()<<" "<<state_point.grav<< endl;
            }

            if(0) // If you need to see map point, change to "if(1)"
            {
                PointVector ().swap(ikdtree.PCL_Storage);
                ikdtree.flatten(ikdtree.Root_Node, ikdtree.PCL_Storage, NOT_RECORD);
                featsFromMap->clear();
                featsFromMap->points = ikdtree.PCL_Storage;
            }

            pointSearchInd_surf.resize(feats_down_size);
            Nearest_Points.resize(feats_down_size);
            int  rematch_num = 0;
            bool nearest_search_en = true; //

            t2 = omp_get_wtime();
            
            /*** iterated state estimation ***/
            double t_update_start = omp_get_wtime();
            double solve_H_time = 0;
            if (ie_grav_obs.cfg.enable) {
                // Experimental IEV3-D4 (F4a/F4b): measure exact tilt-weighted alpha_k on this scan's matched
                // local-map neighborhoods (normal_x == f4_last_write_scan_idx), apply F_w^exact(alpha_k) at t_k^+,
                // and repropagate (x, P) across Measures.imu before IESKF + B2 update.
                if (ie_grav_obs.cfg.v3_write_trans && f4_has_saved_post && f4_prev_last_imu) {
                    const M3D R_rot_pr = state_ie_point.rot.toRotationMatrix();
                    const M3D R_th_pr = ie_R_theta(state_ie_point.theta);
                    const M3D R_map_pr = R_th_pr.transpose() * R_rot_pr;
                    const V3D t_M_pr(state_ie_point.pos[0], state_ie_point.pos[1], state_ie_point.pos[2]);
                    std::vector<double> f4_w(feats_down_size, 0.0);
                    std::vector<double> f4_f(feats_down_size, 0.0);
                    std::vector<uint8_t> f4_ok(feats_down_size, 0);
                    #ifdef MP_EN
                        omp_set_num_threads(MP_PROC_NUM);
                        #pragma omp parallel for
                    #endif
                    for (int i = 0; i < feats_down_size; i++) {
                        const PointType &pb = feats_down_body->points[i];
                        const V3D p_body(pb.x, pb.y, pb.z);
                        const V3D p_I = state_ie_point.offset_R_L_I * p_body + state_ie_point.offset_T_L_I;
                        const V3D q_m = R_map_pr * p_I;
                        const V3D p_m = t_M_pr + q_m;
                        PointType pw;
                        pw.x = static_cast<float>(p_m(0));
                        pw.y = static_cast<float>(p_m(1));
                        pw.z = static_cast<float>(p_m(2));
                        PointVector pts_near;
                        vector<float> sq_dis(NUM_MATCH_POINTS);
                        ikdtree.Nearest_Search(pw, NUM_MATCH_POINTS, pts_near, sq_dis);
                        if (static_cast<int>(pts_near.size()) < NUM_MATCH_POINTS || sq_dis[NUM_MATCH_POINTS - 1] > 5.0f) continue;
                        VF(4) pabcd;
                        if (!esti_plane(pabcd, pts_near, 0.1f)) continue;
                        const float pd2 = pabcd(0) * pw.x + pabcd(1) * pw.y + pabcd(2) * pw.z + pabcd(3);
                        const float score = 1.0f - 0.9f * std::fabs(pd2) / std::sqrt(static_cast<float>(p_body.norm()));
                        if (score <= 0.9f) continue;
                        int cnt_new = 0;
                        for (int j = 0; j < NUM_MATCH_POINTS; j++) {
                            if (static_cast<int>(std::lround(pts_near[j].normal_x)) == f4_last_write_scan_idx) {
                                cnt_new++;
                            }
                        }
                        const V3D n_m(pabcd(0), pabcd(1), pabcd(2));
                        const V3D c_vec = q_m.cross(n_m);
                        const double wi = c_vec(0) * c_vec(0) + c_vec(1) * c_vec(1);
                        f4_w[i] = wi;
                        f4_f[i] = static_cast<double>(cnt_new) / static_cast<double>(NUM_MATCH_POINTS);
                        f4_ok[i] = 1;
                    }
                    double sum_w = 0.0, sum_wf = 0.0, sum_f = 0.0;
                    int cnt_ok = 0;
                    for (int i = 0; i < feats_down_size; i++) {
                        if (!f4_ok[i]) continue;
                        cnt_ok++;
                        sum_f += f4_f[i];
                        sum_w += f4_w[i];
                        sum_wf += f4_w[i] * f4_f[i];
                    }
                    f4_cnt_valid = cnt_ok;
                    f4_alpha_unif = (cnt_ok > 0) ? (sum_f / static_cast<double>(cnt_ok)) : 0.0;
                    f4_alpha_w = (sum_w > 1e-12) ? (sum_wf / sum_w) : f4_alpha_unif;
                    f4_alpha_w = std::max(0.0, std::min(1.0, f4_alpha_w));

                    state_ie x_tr = f4_saved_x_post;
                    Eigen::Matrix<double, 25, 25> P_tr = f4_saved_P_post;
                    const Eigen::Vector2d th_pre_w(x_tr.theta[0], x_tr.theta[1]);
                    const M3D R_pre_prop = x_tr.rot.toRotationMatrix();
                    ie_apply_write_transition(x_tr, P_tr, f4_alpha_w);
                    f4_dth_write = Eigen::Vector2d(x_tr.theta[0], x_tr.theta[1]) - th_pre_w;

                    p_imu_ie->repropagate_ie(Measures, f4_prev_last_imu, f4_prev_last_lidar_end_time, x_tr, P_tr, kf_ie);
                    state_ie_point = kf_ie.get_x();
                    pos_lid = state_ie_point.pos + state_ie_point.rot * state_ie_point.offset_T_L_I;

                    const M3D R_post_prop = state_ie_point.rot.toRotationMatrix();
                    const V3D dphi_p = IeGravityObs::logSO3(R_post_prop * R_pre_prop.transpose());
                    f4_dphi_prop << dphi_p(0), dphi_p(1);
                    f4_v_norm = V3D(state_ie_point.vel[0], state_ie_point.vel[1], state_ie_point.vel[2]).norm();
                    f4_th_pre << state_ie_point.theta[0], state_ie_point.theta[1];

                    // Compute exact pre-LiDAR reg, W, P_DD, C_{phi,omega}
                    Eigen::Matrix<double, 25, 25> Pw = 0.5 * (kf_ie.get_P() + kf_ie.get_P().transpose());
                    Pw.block<3, 25>(3, 0) = R_post_prop * Pw.block<3, 25>(3, 0);
                    Pw.block<25, 3>(0, 3) = Pw.block<25, 3>(0, 3) * R_post_prop.transpose();
                    static constexpr int id4[4] = {3, 4, 21, 22};
                    Eigen::Matrix4d P4;
                    for (int a = 0; a < 4; ++a)
                        for (int b = 0; b < 4; ++b)
                            P4(a, b) = Pw(id4[a], id4[b]);
                    const double s2 = std::sqrt(0.5);
                    Eigen::Matrix4d Tbd;
                    Tbd << s2, 0, s2, 0,  0, s2, 0, s2,  s2, 0, -s2, 0,  0, s2, 0, -s2;
                    const Eigen::Matrix4d Pbd = Tbd * P4 * Tbd.transpose();
                    const Eigen::Matrix2d PDD = Pbd.block<2, 2>(2, 2);
                    const Eigen::Matrix2d PBD = Pbd.block<2, 2>(0, 2);
                    f4_P_DD_pre = 0.5 * PDD.trace();
                    if (std::fabs(PDD.determinant()) > 1e-30) {
                        f4_reg_pre = 0.5 * (PBD * PDD.inverse()).trace();
                    } else {
                        f4_reg_pre = 0.0;
                    }
                    f4_W_pre = 0.5 * (1.0 + f4_reg_pre);
                    Eigen::Matrix2d P_po = Pw.block<2, 3>(3, 15) * R_post_prop.topRows<2>().transpose() + Pw.block<2, 2>(3, 23);
                    f4_C_po_pre = -0.5 * P_po.trace();
                    f4_did_step = true;
                }

                const V3D bg_cur(state_ie_point.bg[0], state_ie_point.bg[1], state_ie_point.bg[2]);
                const V3D omega_e_w = ie_omega_e_w(state_ie_point);
                ie_grav_obs.prepareScan(Measures.imu, bg_cur, ie_R_W_start, omega_e_w,
                                        Measures.lidar_beg_time, Measures.lidar_end_time);

                const auto ie_pre = kf_ie.get_x();
                const auto ie_Ppre = kf_ie.get_P();
                const M3D atmm_R_prop = ie_pre.rot.toRotationMatrix();
                if (ie_grav_obs.cfg.v3_atmm) {
                    atmm_cur_t_end = Measures.lidar_end_time;
                    double ds_pred = V3D(ie_pre.vel[0], ie_pre.vel[1], ie_pre.vel[2]).norm() *
                                     std::max(0.0, Measures.lidar_end_time - Measures.lidar_beg_time);
                    double dt_dummy = 0.0, s_last = 0.0;
                    if (!atmm_mgr.empty()) {
                        atmm_mgr.getEpochAge(atmm_mgr.currentWriteEpoch(), Measures.lidar_end_time, 1e9, dt_dummy, s_last);
                        atmm_cur_s_cum = (1e9 - s_last) + ds_pred;
                    } else {
                        atmm_cur_s_cum = 0.0;
                    }
                }
                const V3D innov_pre = ie_grav_obs.isReady()
                    ? V3D(ie_grav_obs.zK() - ie_grav_obs_model(ie_pre, ie_grav_obs.HBaK(), ie_grav_obs.cfg.g_mag))
                    : V3D(V3D::Zero());
                covariance_callbacks = 0;

                // Step 1: Subspace-decoupled point-to-plane IESKF update (25x25 Joseph)
                kf_ie.update_iterated_dyn_share_ie(LASER_POINT_COV, solve_H_time, ie_grav_obs.cfg.v3_tilt_mode,
                                                   ie_grav_obs.cfg.v3_atmm ? &atmm_gyr_dt_var : nullptr,
                                                   ie_grav_obs.cfg.v3_atmm ? &atmm_beta_ds_var : nullptr);
                V3D atmm_p_lid = Zero3d;
                M3D atmm_R_map_lid = Eye3d;
                V3D atmm_v_body_lid = Zero3d;
                if (ie_grav_obs.cfg.v3_atmm) {
                    const state_ie x_lid = kf_ie.get_x();
                    atmm_p_lid = V3D(x_lid.pos[0], x_lid.pos[1], x_lid.pos[2]);
                    const M3D R_rot_lid = Eigen::Quaterniond(x_lid.rot.toRotationMatrix()).normalized().toRotationMatrix();
                    atmm_R_map_lid = Eigen::Quaterniond(ie_R_theta(x_lid.theta).transpose() * R_rot_lid).normalized().toRotationMatrix();
                    atmm_v_body_lid = atmm_R_map_lid.transpose() * V3D(x_lid.vel[0], x_lid.vel[1], x_lid.vel[2]);
                }
                M3D f4_R_post_lid = M3D::Identity();
                Eigen::Vector2d f4_th_post_lid = Eigen::Vector2d::Zero();
                if (ie_grav_obs.cfg.v3_write_trans) {
                    const auto x_pl = kf_ie.get_x();
                    f4_R_post_lid = x_pl.rot.toRotationMatrix();
                    f4_th_post_lid << x_pl.theta[0], x_pl.theta[1];
                    const V3D dphi_l = IeGravityObs::logSO3(f4_R_post_lid * ie_pre.rot.toRotationMatrix().transpose());
                    f4_dphi_lid << dphi_l(0), dphi_l(1);
                    f4_dth_lid = f4_th_post_lid - Eigen::Vector2d(ie_pre.theta[0], ie_pre.theta[1]);
                }

                // Step 2: Sequential full-state B2 gravity update (unprojected, 25x25 Joseph)
                bool atmm_b2_accepted = false;
                double atmm_b2_chi2 = 0.0;
                M3D atmm_R_g_nom = M3D::Identity();
                if (ie_grav_obs.cfg.v3_atmm) {
                    atmm_b2_accepted = atmm_mgr.applyB2WithChi2Gate(kf_ie, ie_grav_obs, atmm_b2_chi2, atmm_R_g_nom);
                } else if (ie_grav_obs.isReady()) {
                    const double gate = ie_grav_obs.currentGate();
                    const double g_mag = ie_grav_obs.cfg.g_mag;
                    const double sigma_vsm_rad = ie_grav_obs.cfg.sigma_vsm_deg * (M_PI / 180.0);
                    const double W_eff = static_cast<double>(ie_grav_obs.effectiveVelWindow());
                    const double R_g_xy = (g_mag * g_mag * sigma_vsm_rad * sigma_vsm_rad * W_eff) / gate;
                    const double R_g_z  = (ie_grav_obs.cfg.sigma_gz * ie_grav_obs.cfg.sigma_gz) / gate;
                    Eigen::Matrix3d R_g = Eigen::Vector3d(R_g_xy, R_g_xy, R_g_z).asDiagonal();
                    if (iev3_trace::is_active()) iev3_trace::set_b2_meta(gate, W_eff, R_g_xy, R_g_z);
                    ie_apply_b2_update(kf_ie, ie_grav_obs.zK(), ie_grav_obs.HBaK(), R_g, g_mag);
                } else if (iev3_trace::is_active()) {
                    const auto x_nb = kf_ie.get_x();
                    const Eigen::Matrix3d R_nb = x_nb.rot.toRotationMatrix();
                    const Eigen::Vector2d th_nb(x_nb.theta[0], x_nb.theta[1]);
                    iev3_trace::log_b2(
                        false, ie_grav_obs.currentGate(), static_cast<double>(ie_grav_obs.effectiveVelWindow()),
                        0.0, 0.0, R_nb, th_nb, R_nb, th_nb,
                        Eigen::Vector3d::Zero(), Eigen::Matrix3d::Zero(),
                        Eigen::Matrix<double, 25, 3>::Zero(), Eigen::Matrix<double, 25, 1>::Zero(),
                        kf_ie.get_P());
                }

                if (ie_grav_obs.cfg.v3_write_trans) {
                    const auto x_pb = kf_ie.get_x();
                    const M3D R_pb = x_pb.rot.toRotationMatrix();
                    const Eigen::Vector2d th_pb(x_pb.theta[0], x_pb.theta[1]);
                    const V3D dphi_b = IeGravityObs::logSO3(R_pb * f4_R_post_lid.transpose());
                    f4_dphi_b2 << dphi_b(0), dphi_b(1);
                    f4_dth_b2 = th_pb - f4_th_post_lid;
                    f4_th_post = th_pb;
                }

                if (ie_grav_obs.cfg.no_theta) {
                    auto x_post = kf_ie.get_x();
                    auto P_post = kf_ie.get_P();
                    x_post.theta = vect2(Eigen::Vector2d::Zero());
                    P_post.block<2, 25>(21, 0).setZero();
                    P_post.block<25, 2>(0, 21).setZero();
                    P_post(21, 21) = P_post(22, 22) = 1e-10;
                    kf_ie.change_x(x_post);
                    kf_ie.change_P(P_post);
                }

                if (iev3_trace::is_active()) {
                    const auto x_ps = kf_ie.get_x();
                    ie_trace_R_pre_static = x_ps.rot.toRotationMatrix();
                    ie_trace_th_pre_static << x_ps.theta[0], x_ps.theta[1];
                }
                // Step 3: Online static startup detection & unified kappa=1 prior anchor
                p_imu_ie->updateStaticStartup(Measures.imu, kf_ie, Measures.lidar_end_time);

                // Step 4 (V4-C ATMM): Chart-Covariant Velocity Decoupling + 7D Inertial-Gravity RTS Smoother
                bool atmm_step_had_prev = false;
                V3D atmm_step_p_prev = Zero3d;
                M3D atmm_step_R_prev = Eye3d;
                if (ie_grav_obs.cfg.v3_atmm) {
                    atmm_step_had_prev = atmm_has_prev_chart_pose;
                    atmm_step_p_prev = atmm_prev_p_in_cur_chart;
                    atmm_step_R_prev = atmm_prev_R_in_cur_chart;

                    atmm_mgr.stepAndLevel(
                        Measures.lidar_end_time,
                        atmm_p_lid,
                        atmm_R_prop,
                        kf_ie,
                        ie_grav_obs,
                        atmm_b2_accepted,
                        atmm_R_g_nom,
                        p_imu_ie->is_static_confirmed(),
                        p_imu_ie->static_var_sens_used(),
                        ikdtree,
                        LocalMap_Points,
                        filter_size_map_min);

                    state_ie x_tr = kf_ie.get_x();
                    const M3D R_new = Eigen::Quaterniond(x_tr.rot.toRotationMatrix()).normalized().toRotationMatrix();
                    const M3D R_map_new = Eigen::Quaterniond(ie_R_theta(x_tr.theta).transpose() * R_new).normalized().toRotationMatrix();
                    x_tr.rot = SO3(R_new);
                    x_tr.pos = vect3(atmm_p_lid);
                    x_tr.vel = vect3(R_new * atmm_v_body_lid);
                    kf_ie.change_x(x_tr);

                    atmm_prev_p_in_cur_chart = atmm_p_lid;
                    atmm_prev_R_in_cur_chart = R_map_new;
                    atmm_has_prev_chart_pose = true;
                }

                state_ie_point = kf_ie.get_x();
                const auto P_final = kf_ie.get_P();
                const Eigen::Vector2d th_post(state_ie_point.theta[0], state_ie_point.theta[1]);
                const Eigen::Vector2d wE_post(state_ie_point.w_E[0], state_ie_point.w_E[1]);
                const V3D p_W_cur(state_ie_point.pos[0], state_ie_point.pos[1], state_ie_point.pos[2]);
                const M3D R_th_post = ie_R_theta(th_post);
                const M3D R_post = state_ie_point.rot.toRotationMatrix();

                if (!ie_has_prev_pW) {
                    ie_p_W_prev = p_W_cur;
                    ie_last_ds = 0.0;
                    ie_has_prev_pW = true;
                } else {
                    ie_last_ds = (p_W_cur - ie_p_W_prev).norm();
                    ie_p_W_prev = p_W_cur;
                }

                // Push gauge-invariant map pose to B2 gravity velocity buffer
                if (ie_grav_obs.cfg.v3_atmm) {
                    ie_grav_obs.pushChartConsistentStep(
                        atmm_step_R_prev, atmm_step_p_prev,
                        atmm_R_map_lid, atmm_p_lid,
                        Measures.lidar_end_time, atmm_step_had_prev);
                } else {
                    ie_grav_obs.pushPosterior(R_th_post.transpose() * R_post, p_W_cur, Measures.lidar_end_time);
                }

                const V3D innov_post = ie_grav_obs.isReady()
                    ? V3D(ie_grav_obs.zK() - ie_grav_obs_model(state_ie_point, ie_grav_obs.HBaK(), ie_grav_obs.cfg.g_mag))
                    : V3D(V3D::Zero());
                Eigen::Quaterniond q_post(state_ie_point.rot.coeffs()[3],
                                          state_ie_point.rot.coeffs()[0],
                                          state_ie_point.rot.coeffs()[1],
                                          state_ie_point.rot.coeffs()[2]);
                ie_grav_obs.writeDiagRow(
                    Measures.lidar_end_time,
                    Measures.lidar_end_time - first_lidar_time,
                    effct_feat_num,
                    th_post,
                    p_W_cur,
                    p_W_cur,
                    q_post,
                    V3D(state_ie_point.vel[0], state_ie_point.vel[1], state_ie_point.vel[2]),
                    V3D(state_ie_point.bg[0], state_ie_point.bg[1], state_ie_point.bg[2]),
                    V3D(state_ie_point.ba[0], state_ie_point.ba[1], state_ie_point.ba[2]),
                    wE_post,
                    P_final,
                    innov_pre,
                    innov_post,
                    ie_last_ds);

                if (covariance_log.is_open()) {
                    const Eigen::AngleAxisd cov_aa(ie_pre.rot.conjugate() * state_ie_point.rot);
                    const Eigen::Vector3d cov_delta = cov_aa.axis() * cov_aa.angle();
                    covariance_log << Measures.lidar_beg_time << "," << Measures.lidar_end_time << "," << Measures.imu.size()
                        << "," << (Measures.imu.empty()?0:Measures.imu.front()->header.stamp.toSec())
                        << "," << (Measures.imu.empty()?0:Measures.imu.back()->header.stamp.toSec())
                        << "," << last_timestamp_imu << "," << covariance_callbacks << "," << effct_feat_num
                        << "," << (effct_feat_num>0?res_mean_last:std::numeric_limits<double>::quiet_NaN());
                    covariance_state_ie(ie_pre, V3D(ie_pre.pos[0], ie_pre.pos[1], ie_pre.pos[2]));
                    covariance_state_ie(state_ie_point, p_W_cur);
                    for(int j=0;j<23;j++) covariance_log << "," << ie_Ppre(j,j);
                    for(int j=0;j<23;j++) covariance_log << "," << P_final(j,j);
                    for(int j=0;j<3;j++) covariance_log << "," << cov_delta[j];
                    covariance_log << "\n";
                }

                euler_cur = SO3ToEuler(state_ie_point.rot);
                pos_lid = ie_grav_obs.cfg.v3_map_frame_insert
                    ? V3D(state_ie_point.pos + R_th_post.transpose() * (state_ie_point.rot * state_ie_point.offset_T_L_I))
                    : V3D(state_ie_point.pos + state_ie_point.rot * state_ie_point.offset_T_L_I);
                geoQuat.x = state_ie_point.rot.coeffs()[0];
                geoQuat.y = state_ie_point.rot.coeffs()[1];
                geoQuat.z = state_ie_point.rot.coeffs()[2];
                geoQuat.w = state_ie_point.rot.coeffs()[3];
            } else {
            if (vag_anchor.cfg.enable && p_imu->is_imu_inited()) {
                if (!vag_anchor.isInitialized()) {
                    V3D g0(state_point.grav[0], state_point.grav[1], state_point.grav[2]);
                    vag_anchor.initFromStaticGravity(g0, G_m_s2);
                    if (vag_anchor.shouldLockGravity()) {
                        auto P_init = kf.get_P();
                        P_init.block<2, 23>(21, 0).setZero();
                        P_init.block<23, 2>(0, 21).setZero();
                        P_init(21, 21) = 1e-10;
                        P_init(22, 22) = 1e-10;
                        kf.change_P(P_init);
                    }
                    if (vag_anchor.cfg.lock_ba) {
                        auto P_init = kf.get_P();
                        P_init.block<3, 23>(18, 0).setZero();
                        P_init.block<23, 3>(0, 18).setZero();
                        P_init(18, 18) = 1e-10;
                        P_init(19, 19) = 1e-10;
                        P_init(20, 20) = 1e-10;
                        kf.change_P(P_init);
                    }
                }
                V3D bg_cur(state_point.bg[0], state_point.bg[1], state_point.bg[2]);
                vag_anchor.prepareScan(Measures.imu, bg_cur, p_imu->get_acc_scale(), Measures.lidar_beg_time, Measures.lidar_end_time);
            }
            if (p_imu->is_imu_inited()) {
                if (grav_proc_noise > 0.0) {
                    double dt_grav = (last_grav_noise_time > 0.0)
                        ? (Measures.lidar_end_time - last_grav_noise_time)
                        : (Measures.lidar_end_time - Measures.lidar_beg_time);
                    if (dt_grav > 0.0 && dt_grav < 1.0) {
                        auto P_g = kf.get_P();
                        P_g(21, 21) += grav_proc_noise * dt_grav;
                        P_g(22, 22) += grav_proc_noise * dt_grav;
                        kf.change_P(P_g);
                    }
                }
                last_grav_noise_time = Measures.lidar_end_time;
            }
            const auto covariance_pre = kf.get_x();
            const auto covariance_Ppre = kf.get_P();
            covariance_callbacks=0;
            vag_last_w_roll = 0.0;
            vag_last_w_pitch = 0.0;
            kf.update_iterated_dyn_share_modified(LASER_POINT_COV, solve_H_time);
            if (vag_anchor.cfg.enable && vag_anchor.isInitialized()) {
                auto x_post = kf.get_x();
                auto P_post = kf.get_P();
                bool changed_x = false, changed_P = false;
                if (vag_anchor.shouldLockGravity()) {
                    x_post.grav = S2(vag_anchor.gInit());
                    P_post.block<2, 23>(21, 0).setZero();
                    P_post.block<23, 2>(0, 21).setZero();
                    P_post(21, 21) = 1e-10;
                    P_post(22, 22) = 1e-10;
                    changed_x = true;
                    changed_P = true;
                }
                if (vag_anchor.cfg.lock_ba) {
                    x_post.ba = vect3(V3D::Zero());
                    P_post.block<3, 23>(18, 0).setZero();
                    P_post.block<23, 3>(0, 18).setZero();
                    P_post(18, 18) = 1e-10;
                    P_post(19, 19) = 1e-10;
                    P_post(20, 20) = 1e-10;
                    changed_x = true;
                    changed_P = true;
                } else if (vag_anchor.cfg.ba_max_norm > 0.0) {
                    V3D ba_v(x_post.ba[0], x_post.ba[1], x_post.ba[2]);
                    if (ba_v.norm() > vag_anchor.cfg.ba_max_norm) {
                        ba_v = ba_v.normalized() * vag_anchor.cfg.ba_max_norm;
                        x_post.ba = vect3(ba_v);
                        changed_x = true;
                    }
                }
                if (changed_x) kf.change_x(x_post);
                if (changed_P) kf.change_P(P_post);
                vag_anchor.writeDiagLogRow(Measures.lidar_end_time, vag_last_w_roll, vag_last_w_pitch);
                vag_anchor.pushPosterior(x_post.rot.toRotationMatrix(), V3D(x_post.pos[0], x_post.pos[1], x_post.pos[2]), Measures.lidar_end_time);
                if (vag_anchor.cfg.auto_bias_enable && vag_anchor.autoPairs() > 0) {
                    const auto &ba_id = vag_anchor.autoBias();
                    ROS_INFO_THROTTLE(10.0, "[VAG_AUTO_BIAS] pairs=%d b_xy=[%+.4f, %+.4f] m/s^2 (pitch_comp=%+.3f deg, roll_comp=%+.3f deg)",
                                      vag_anchor.autoPairs(), ba_id[0], ba_id[1],
                                      -std::asin(std::max(-1.0, std::min(1.0, ba_id[0] / G_m_s2))) * 180.0 / M_PI,
                                      std::asin(std::max(-1.0, std::min(1.0, ba_id[1] / G_m_s2))) * 180.0 / M_PI);
                }
            }
            if(covariance_log.is_open()) {
                const auto covariance_post = kf.get_x();
                const auto covariance_Ppost = kf.get_P();
                const Eigen::AngleAxisd covariance_aa(covariance_pre.rot.conjugate()*covariance_post.rot);
                const Eigen::Vector3d covariance_delta=covariance_aa.axis()*covariance_aa.angle();
                covariance_log << Measures.lidar_beg_time << "," << Measures.lidar_end_time << "," << Measures.imu.size()
                    << "," << (Measures.imu.empty()?0:Measures.imu.front()->header.stamp.toSec())
                    << "," << (Measures.imu.empty()?0:Measures.imu.back()->header.stamp.toSec())
                    << "," << last_timestamp_imu << "," << covariance_callbacks << "," << effct_feat_num
                    << "," << (effct_feat_num>0?res_mean_last:std::numeric_limits<double>::quiet_NaN());
                covariance_state(covariance_pre); covariance_state(covariance_post);
                for(int j=0;j<23;j++) covariance_log << "," << covariance_Ppre(j,j);
                for(int j=0;j<23;j++) covariance_log << "," << covariance_Ppost(j,j);
                for(int j=0;j<3;j++) covariance_log << "," << covariance_delta[j];
                covariance_log << "\n";
            }
            state_point = kf.get_x();
            euler_cur = SO3ToEuler(state_point.rot);
            pos_lid = state_point.pos + state_point.rot * state_point.offset_T_L_I;
            geoQuat.x = state_point.rot.coeffs()[0];
            geoQuat.y = state_point.rot.coeffs()[1];
            geoQuat.z = state_point.rot.coeffs()[2];
            geoQuat.w = state_point.rot.coeffs()[3];
            }

            double t_update_end = omp_get_wtime();

            /******* Publish odometry *******/
            publish_odometry(pubOdomAftMapped);

            int stats_n_match = 0;
            double stats_L_eff_rms = 0.0;
            std::string stats_age_hist;
            if (map_stats_log.is_open()) {
                std::array<int, 2001> age_counts{};
                double sum_rho_h_sq = 0.0;
                for (int i = 0; i < feats_down_size; i++) {
                    if (!point_selected_surf[i]) continue;
                    stats_n_match++;
                    const PointType &pb = feats_down_body->points[i];
                    V3D p_b = state_point.offset_R_L_I * V3D(pb.x, pb.y, pb.z) + state_point.offset_T_L_I;
                    sum_rho_h_sq += p_b.x() * p_b.x() + p_b.y() * p_b.y();
                    const PointVector &pts_near = Nearest_Points[i];
                    const int cnt_near = std::min<int>(NUM_MATCH_POINTS, static_cast<int>(pts_near.size()));
                    if (cnt_near > 0) {
                        double sum_age = 0.0;
                        for (int j = 0; j < cnt_near; j++) {
                            int birth = static_cast<int>(std::lround(pts_near[j].normal_x));
                            int a = map_scan_idx - birth;
                            if (a < 0) a = 0;
                            sum_age += a;
                        }
                        int age_int = static_cast<int>(std::lround(sum_age / cnt_near));
                        if (age_int < 0) age_int = 0;
                        if (age_int > 2000) age_int = 2000;
                        age_counts[age_int]++;
                    }
                }
                if (stats_n_match > 0) {
                    stats_L_eff_rms = std::sqrt(sum_rho_h_sq / static_cast<double>(stats_n_match));
                }
                std::ostringstream oss;
                bool first_tok = true;
                for (int a = 0; a <= 2000; a++) {
                    if (age_counts[a] > 0) {
                        if (!first_tok) oss << ';';
                        oss << a << ':' << age_counts[a];
                        first_tok = false;
                    }
                }
                stats_age_hist = oss.str();
            }

            /*** add the feature points to map kdtree ***/
            t3 = omp_get_wtime();
            map_incremental();
            t5 = omp_get_wtime();
            if (ie_grav_obs.cfg.enable && ie_grav_obs.cfg.v3_write_trans) {
                if (f4_alpha_log.is_open() && f4_did_step) {
                    f4_alpha_log << Measures.lidar_end_time << ","
                                 << (Measures.lidar_end_time - first_lidar_time) << ","
                                 << f4_v_norm << ","
                                 << f4_alpha_w << "," << f4_alpha_unif << "," << f4_cnt_valid << ","
                                 << last_added_ds << "," << last_added_nods << ","
                                 << f4_reg_pre << "," << f4_W_pre << "," << f4_P_DD_pre << "," << f4_C_po_pre << ","
                                 << f4_dphi_prop(0) << "," << f4_dphi_prop(1) << ","
                                 << f4_dphi_lid(0) << "," << f4_dphi_lid(1) << ","
                                 << f4_dth_lid(0) << "," << f4_dth_lid(1) << ","
                                 << f4_dphi_b2(0) << "," << f4_dphi_b2(1) << ","
                                 << f4_dth_b2(0) << "," << f4_dth_b2(1) << ","
                                 << f4_dth_write(0) << "," << f4_dth_write(1) << ","
                                 << f4_th_pre(0) << "," << f4_th_pre(1) << ","
                                 << f4_th_post(0) << "," << f4_th_post(1) << "\n";
                }
                f4_saved_x_post = kf_ie.get_x();
                f4_saved_P_post = kf_ie.get_P();
                f4_last_write_scan_idx = map_scan_idx;
                f4_has_saved_post = true;
            }
            if (ie_grav_obs.cfg.enable && iev3_trace::is_active()) {
                const Eigen::Vector2d th_f(state_ie_point.theta[0], state_ie_point.theta[1]);
                const M3D R_f = state_ie_point.rot.toRotationMatrix();
                const M3D R_m = ie_R_theta(th_f).transpose() * R_f;
                iev3_trace::log_post_map(
                    ie_trace_R_pre_static, ie_trace_th_pre_static,
                    R_f, th_f, R_m,
                    V3D(state_ie_point.pos[0], state_ie_point.pos[1], state_ie_point.pos[2]),
                    V3D(state_ie_point.vel[0], state_ie_point.vel[1], state_ie_point.vel[2]),
                    feats_down_size, effct_feat_num, add_point_size,
                    last_added_ds, last_added_nods, ikdtree.validnum());
            }

            if (map_stats_log.is_open()) {
                map_stats_log << std::fixed << std::setprecision(6) << lidar_end_time << ','
                              << feats_down_size << ','
                              << stats_n_match << ','
                              << last_added_ds << ','
                              << last_added_nods << ','
                              << ikdtree.validnum() << ','
                              << std::setprecision(4) << stats_L_eff_rms << ','
                              << stats_age_hist << '\n';
                map_stats_log.flush();
            }
            map_scan_idx++;
            
            /******* Publish points *******/
            if (path_en)                         publish_path(pubPath);
            if (scan_pub_en || pcd_save_en)      publish_frame_world(pubLaserCloudFull);
            if (scan_pub_en && scan_body_pub_en) publish_frame_body(pubLaserCloudFull_body);
            // publish_effect_world(pubLaserCloudEffect);
            // publish_map(pubLaserCloudMap);

            /*** Debug variables ***/
            if (runtime_pos_log)
            {
                frame_num ++;
                kdtree_size_end = ikdtree.size();
                aver_time_consu = aver_time_consu * (frame_num - 1) / frame_num + (t5 - t0) / frame_num;
                aver_time_icp = aver_time_icp * (frame_num - 1)/frame_num + (t_update_end - t_update_start) / frame_num;
                aver_time_match = aver_time_match * (frame_num - 1)/frame_num + (match_time)/frame_num;
                aver_time_incre = aver_time_incre * (frame_num - 1)/frame_num + (kdtree_incremental_time)/frame_num;
                aver_time_solve = aver_time_solve * (frame_num - 1)/frame_num + (solve_time + solve_H_time)/frame_num;
                aver_time_const_H_time = aver_time_const_H_time * (frame_num - 1)/frame_num + solve_time / frame_num;
                T1[time_log_counter] = Measures.lidar_beg_time;
                s_plot[time_log_counter] = t5 - t0;
                s_plot2[time_log_counter] = feats_undistort->points.size();
                s_plot3[time_log_counter] = kdtree_incremental_time;
                s_plot4[time_log_counter] = kdtree_search_time;
                s_plot5[time_log_counter] = kdtree_delete_counter;
                s_plot6[time_log_counter] = kdtree_delete_time;
                s_plot7[time_log_counter] = kdtree_size_st;
                s_plot8[time_log_counter] = kdtree_size_end;
                s_plot9[time_log_counter] = aver_time_consu;
                s_plot10[time_log_counter] = add_point_size;
                time_log_counter ++;
                printf("[ mapping ]: time: IMU + Map + Input Downsample: %0.6f ave match: %0.6f ave solve: %0.6f  ave ICP: %0.6f  map incre: %0.6f ave total: %0.6f icp: %0.6f construct H: %0.6f \n",t1-t0,aver_time_match,aver_time_solve,t3-t1,t5-t3,aver_time_consu,aver_time_icp, aver_time_const_H_time);
                ext_euler = SO3ToEuler(state_point.offset_R_L_I);
                fout_out << setw(20) << Measures.lidar_beg_time - first_lidar_time << " " << euler_cur.transpose() << " " << state_point.pos.transpose()<< " " << ext_euler.transpose() << " "<<state_point.offset_T_L_I.transpose()<<" "<< state_point.vel.transpose() \
                <<" "<<state_point.bg.transpose()<<" "<<state_point.ba.transpose()<<" "<<state_point.grav<<" "<<feats_undistort->points.size()<<endl;
                dump_lio_state_to_log(fp);
            }
        }

        status = ros::ok();
        rate.sleep();
    }

    /**************** save map ****************/
    /* 1. make sure you have enough memories
    /* 2. pcd save will largely influence the real-time performences **/
    if (pcl_wait_save->size() > 0 && pcd_save_en)
    {
        string file_name = string("scans.pcd");
        string all_points_dir(string(string(ROOT_DIR) + "PCD/") + file_name);
        pcl::PCDWriter pcd_writer;
        cout << "current scan saved to /PCD/" << file_name<<endl;
        pcd_writer.writeBinary(all_points_dir, *pcl_wait_save);
    }

    fout_out.close();
    fout_pre.close();
    vag_anchor.closeDiagLog();
    ie_grav_obs.closeDiagLog();
    if (map_stats_log.is_open()) map_stats_log.close();

    if (runtime_pos_log)
    {
        vector<double> t, s_vec, s_vec2, s_vec3, s_vec4, s_vec5, s_vec6, s_vec7;    
        FILE *fp2;
        string log_dir = root_dir + "/Log/fast_lio_time_log.csv";
        fp2 = fopen(log_dir.c_str(),"w");
        fprintf(fp2,"time_stamp, total time, scan point size, incremental time, search time, delete size, delete time, tree size st, tree size end, add point size, preprocess time\n");
        for (int i = 0;i<time_log_counter; i++){
            fprintf(fp2,"%0.8f,%0.8f,%d,%0.8f,%0.8f,%d,%0.8f,%d,%d,%d,%0.8f\n",T1[i],s_plot[i],int(s_plot2[i]),s_plot3[i],s_plot4[i],int(s_plot5[i]),s_plot6[i],int(s_plot7[i]),int(s_plot8[i]), int(s_plot10[i]), s_plot11[i]);
            t.push_back(T1[i]);
            s_vec.push_back(s_plot9[i]);
            s_vec2.push_back(s_plot3[i] + s_plot6[i]);
            s_vec3.push_back(s_plot4[i]);
            s_vec5.push_back(s_plot[i]);
        }
        fclose(fp2);
    }

    return 0;
}
