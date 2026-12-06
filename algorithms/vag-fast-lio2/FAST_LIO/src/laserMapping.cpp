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
VagGravityAnchor vag_anchor;
double vag_last_w_roll = 0.0;
double vag_last_w_pitch = 0.0;
IeGravityObs ie_grav_obs;
esekfom::esekf<state_ie, 14, input_ikfom> kf_ie;
state_ie state_ie_point;
shared_ptr<ImuProcessIE> p_imu_ie(new ImuProcessIE());
bool ie_ba_frozen = true;
bool ie_ba_was_frozen = true;
bool ie_bg_frozen = true;
bool ie_theta_frozen = false;
bool ie_has_prev_tM = false;
V3D ie_t_M_prev(Zero3d);
V3D ie_p_W(Zero3d);
V3D ie_p_W_raw(Zero3d);
Eigen::Vector2d ie_theta_out(0.0, 0.0);
double ie_last_ds = 0.0;
Eigen::Vector2d ie_theta_ins(0.0, 0.0);
std::ofstream ie_raw_tum_log;
double ie_last_raw_tum_t = -1.0;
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


inline void pointBodyToMap_ie_with_theta(PointType const * const pi, PointType * const po, const state_ie &s, const Eigen::Vector2d &th)
{
    V3D p_body(pi->x, pi->y, pi->z);
    V3D p_I = s.offset_R_L_I * p_body + s.offset_T_L_I;
    V3D p_m = V3D(s.pos[0], s.pos[1], s.pos[2]) + ie_R_theta(th).transpose() * (s.rot.toRotationMatrix() * p_I);
    po->x = p_m(0);
    po->y = p_m(1);
    po->z = p_m(2);
    po->intensity = pi->intensity;
}

void pointBodyToWorld(PointType const * const pi, PointType * const po)
{
    if (ie_grav_obs.cfg.enable) {
        pointBodyToMap_ie_with_theta(pi, po, state_ie_point, ie_theta_ins);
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
        V3D p_m = ie_point_to_map(state_ie_point, p_body);
        po[0] = p_m(0);
        po[1] = p_m(1);
        po[2] = p_m(2);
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
        pointBodyToMap_ie_with_theta(pi, po, state_ie_point, Eigen::Vector2d(state_ie_point.theta[0], state_ie_point.theta[1]));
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
        pointBodyToWorld(&(feats_down_body->points[i]), &(feats_down_world->points[i]));
        feats_down_world->points[i].normal_x = static_cast<float>(map_scan_idx);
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
        out.pose.position.x = ie_p_W(0);
        out.pose.position.y = ie_p_W(1);
        out.pose.position.z = ie_p_W(2);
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
    auto P = ie_grav_obs.cfg.enable ? kf_ie.get_P() : kf.get_P();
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
        V3D p_m = t_M + R_map_body * p_I;
        point_world.x = p_m(0);
        point_world.y = p_m(1);
        point_world.z = p_m(2);
        point_world.intensity = point_body.intensity;

        vector<float> pointSearchSqDis(NUM_MATCH_POINTS);
        auto &points_near = Nearest_Points[i];

        if (ekfom_data.converge)
        {
            ikdtree.Nearest_Search(point_world, NUM_MATCH_POINTS, points_near, pointSearchSqDis);
            point_selected_surf[i] = points_near.size() < NUM_MATCH_POINTS ? false : pointSearchSqDis[NUM_MATCH_POINTS - 1] > 5 ? false : true;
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

    const int grav_rows = ie_grav_obs.isReady() ? 3 : 0;
    ekfom_data.h_x = MatrixXd::Zero(effct_feat_num + grav_rows, 23);
    ekfom_data.h.resize(effct_feat_num + grav_rows);

    for (int i = 0; i < effct_feat_num; i++)
    {
        const PointType &laser_p = laserCloudOri->points[i];
        const PointType &norm_p  = corr_normvect->points[i];
        V3D p_L(laser_p.x, laser_p.y, laser_p.z);
        V3D n_M(norm_p.x, norm_p.y, norm_p.z);
        ekfom_data.h_x.row(i) = ie_point_plane_jac(s, p_L, n_M, extrinsic_est_en, ie_grav_obs.cfg.no_theta || ie_theta_frozen);
        ekfom_data.h(i) = -norm_p.intensity;
    }

    if (grav_rows == 3)
    {
        const double gate = ie_grav_obs.currentGate();
        const double g_mag = ie_grav_obs.cfg.g_mag;
        const double sigma_vsm_rad = ie_grav_obs.cfg.sigma_vsm_deg * (M_PI / 180.0);
        const double W_eff = static_cast<double>(ie_grav_obs.effectiveVelWindow());
        const double R_g_xy = (g_mag * g_mag * sigma_vsm_rad * sigma_vsm_rad * W_eff) / gate;
        const double R_g_z  = (ie_grav_obs.cfg.sigma_gz * ie_grav_obs.cfg.sigma_gz) / gate;
        const double w_xy = std::sqrt(LASER_POINT_COV / R_g_xy);
        const double w_z  = std::sqrt(LASER_POINT_COV / R_g_z);
        Eigen::DiagonalMatrix<double, 3> W_g(w_xy, w_xy, w_z);

        const M3D &H_ba_k = ie_grav_obs.HBaK();
        const V3D h_g = ie_grav_obs_model(s, H_ba_k, g_mag);
        const V3D innov_g = ie_grav_obs.zK() - h_g;

        M3D H_rot, H_ba;
        ie_grav_obs_jac(s, H_ba_k, H_rot, H_ba, g_mag);
        ekfom_data.h_x.block<3, 3>(effct_feat_num, 3) = W_g * H_rot;
        if (!ie_ba_frozen) {
            ekfom_data.h_x.block<3, 3>(effct_feat_num, 18) = W_g * H_ba;
        }
        ekfom_data.h.segment<3>(effct_feat_num) = W_g * innov_g;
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
    nh.param<bool>("ie/no_theta", ie_grav_obs.cfg.no_theta, false);
    nh.param<bool>("ie/map_level", ie_grav_obs.cfg.map_level, false);
    nh.param<double>("ie/map_level_L0", ie_grav_obs.cfg.map_level_L0, 50.0);
    nh.param<int>("ie/vel_window", ie_grav_obs.cfg.vel_window, 7);
    nh.param<double>("ie/norm_gate_sigma", ie_grav_obs.cfg.norm_gate_sigma, 0.6);
    nh.param<double>("ie/sigma_vsm_deg", ie_grav_obs.cfg.sigma_vsm_deg, 0.3182);
    nh.param<double>("ie/sigma_gz", ie_grav_obs.cfg.sigma_gz, 0.30);
    nh.param<double>("ie/grav_start_T", ie_grav_obs.cfg.grav_start_T, 1.0);
    nh.param<double>("ie/ba_freeze_T", ie_grav_obs.cfg.ba_freeze_T, 5.0);
    nh.param<bool>("ie/init_relevel", ie_grav_obs.cfg.init_relevel, true);
    nh.param<double>("ie/init_relevel_T", ie_grav_obs.cfg.init_relevel_T, 5.0);
    nh.param<double>("ie/init_static_disp_m", ie_grav_obs.cfg.init_static_disp_m, 0.05);
    nh.param<double>("ie/init_static_vel_mps", ie_grav_obs.cfg.init_static_vel_mps, 0.10);
    nh.param<double>("ie/init_static_gyr_deg_s", ie_grav_obs.cfg.init_static_gyr_deg_s, 0.5);
    nh.param<double>("ie/q_theta_deg2_per_m", ie_grav_obs.cfg.q_theta_deg2_per_m, 0.0025);
    nh.param<double>("ie/v_static_thresh", ie_grav_obs.cfg.v_static_thresh, 0.05);
    nh.param<double>("ie/gyr_cov", ie_grav_obs.cfg.gyr_cov, 1.9039e-9);
    nh.param<double>("ie/acc_cov", ie_grav_obs.cfg.acc_cov, 0.25);
    nh.param<double>("ie/b_gyr_cov_xy", ie_grav_obs.cfg.b_gyr_cov_xy, 1.4e-12);
    nh.param<double>("ie/b_gyr_cov_z", ie_grav_obs.cfg.b_gyr_cov_z, 3.92e-14);
    nh.param<double>("ie/b_acc_cov", ie_grav_obs.cfg.b_acc_cov, 3.208e-9);
    nh.param<double>("ie/init_sigma_rot_xy_deg", ie_grav_obs.cfg.init_sigma_rot_xy_deg, 2.0);
    nh.param<double>("ie/init_sigma_theta_deg", ie_grav_obs.cfg.init_sigma_theta_deg, 2.0);
    nh.param<double>("ie/init_sigma_ba_mg", ie_grav_obs.cfg.init_sigma_ba_mg, 0.51);
    nh.param<double>("ie/init_sigma_bg_static_dph", ie_grav_obs.cfg.init_sigma_bg_static_dph, 30.0);
    nh.param<double>("ie/init_sigma_bg_dynamic_dph", ie_grav_obs.cfg.init_sigma_bg_dynamic_dph, 300.0);
    nh.param<double>("ie/output_smooth_L", ie_grav_obs.cfg.output_smooth_L, 50.0);
    nh.param<std::string>("ie/raw_traj_file", ie_grav_obs.cfg.raw_traj_file, "");
    nh.param<std::string>("ie/diag_log_file", ie_grav_obs.cfg.diag_log_file, "");
    ie_grav_obs.reset();
    if (ie_grav_obs.cfg.enable) {
        if (!ie_grav_obs.cfg.diag_log_file.empty() && !ie_grav_obs.openDiagLog()) {
            ROS_WARN("[IE] Failed to open ie/diag_log_file='%s'", ie_grav_obs.cfg.diag_log_file.c_str());
        }
        if (ie_grav_obs.cfg.raw_traj_file.empty()) {
            std::string ref_path = ie_grav_obs.cfg.diag_log_file;
            if (ref_path.empty()) {
                const char *cov_env = std::getenv("FAST_COVARIANCE_LOG");
                if (cov_env && cov_env[0] != '\0') ref_path = cov_env;
            }
            if (!ref_path.empty()) {
                const auto slash = ref_path.find_last_of('/');
                if (slash != std::string::npos) {
                    ie_grav_obs.cfg.raw_traj_file = ref_path.substr(0, slash + 1) + "trajectory_raw.tum";
                } else {
                    ie_grav_obs.cfg.raw_traj_file = "trajectory_raw.tum";
                }
            }
        }
        if (!ie_grav_obs.cfg.raw_traj_file.empty()) {
            ie_raw_tum_log.open(ie_grav_obs.cfg.raw_traj_file, std::ios::out | std::ios::trunc);
            if (!ie_raw_tum_log.is_open()) {
                ROS_WARN("[IE] Failed to open ie/raw_traj_file='%s'", ie_grav_obs.cfg.raw_traj_file.c_str());
            }
        }
        ROS_INFO("[IE] Enabled: init_relevel=%d(T=%.1fs) no_theta=%d output_smooth_L=%.1fm map_level=%d(L0=%.1f) W=%d sigma_vsm=%.4fdeg q_th=%.4e deg2/m gyr=%.3e acc=%.3e bg_xy=%.3e bg_z=%.3e ba=%.3e ba_init=%.3fmg raw_traj='%s'",
                 ie_grav_obs.cfg.init_relevel ? 1 : 0, ie_grav_obs.cfg.init_relevel_T,
                 ie_grav_obs.cfg.no_theta ? 1 : 0,
                 ie_grav_obs.cfg.output_smooth_L,
                 ie_grav_obs.cfg.map_level ? 1 : 0, ie_grav_obs.cfg.map_level_L0,
                 ie_grav_obs.effectiveVelWindow(), ie_grav_obs.cfg.sigma_vsm_deg,
                 ie_grav_obs.cfg.q_theta_deg2_per_m,
                 ie_grav_obs.cfg.gyr_cov, ie_grav_obs.cfg.acc_cov,
                 ie_grav_obs.cfg.b_gyr_cov_xy, ie_grav_obs.cfg.b_gyr_cov_z,
                 ie_grav_obs.cfg.b_acc_cov, ie_grav_obs.cfg.init_sigma_ba_mg,
                 ie_grav_obs.cfg.raw_traj_file.c_str());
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
    double epsi[23] = {0.001};
    fill(epsi, epsi+23, 0.001);
    kf.init_dyn_share(get_f, df_dx, df_dw, h_share_model, NUM_MAX_ITERATIONS, epsi);
    if (ie_grav_obs.cfg.enable) {
        p_imu_ie->set_config(ie_grav_obs.cfg);
        p_imu_ie->set_extrinsic(Lidar_T_wrt_IMU, Lidar_R_wrt_IMU);
        p_imu_ie->lidar_type = lidar_type;
        kf_ie.init_dyn_share(get_f_ie, df_dx_ie, df_dw_ie, h_share_model_ie, NUM_MAX_ITERATIONS, epsi);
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
                    ie_grav_obs.observeInitImu(Measures.imu, first_lidar_time);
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

            if (ie_grav_obs.cfg.enable) {
                ie_grav_obs.observeInitImu(Measures.imu, first_lidar_time);
                const double elapsed_now = Measures.lidar_end_time - first_lidar_time;
                ie_ba_frozen = (elapsed_now < ie_grav_obs.cfg.ba_freeze_T);
                if (p_imu_ie->is_imu_inited() && ie_ba_was_frozen && !ie_ba_frozen) {
                    // PRELOCK_IE3 B3: preserve P(rot, ba) and P_ba at unlock; do not overwrite P
                    const auto P_cur = kf_ie.get_P();
                    ie_ba_was_frozen = false;
                    ROS_INFO("[IE] Unlocked b_a at elapsed=%.3fs (B3 preserved P: sigma_ba=[%.3f, %.3f, %.3f] mg, |P_rot_ba|=%.3e)",
                             elapsed_now,
                             std::sqrt(std::max(0.0, P_cur(18, 18))) / 9.81e-3,
                             std::sqrt(std::max(0.0, P_cur(19, 19))) / 9.81e-3,
                             std::sqrt(std::max(0.0, P_cur(20, 20))) / 9.81e-3,
                             P_cur.block<3, 3>(3, 18).norm());
                }
                ie_bg_frozen = !ie_grav_obs.isInitStaticDecided();
                ie_theta_frozen = ie_grav_obs.isThetaFrozen();
                p_imu_ie->Process(Measures, kf_ie, feats_undistort, ie_ba_frozen, ie_theta_frozen, ie_bg_frozen);
                state_ie_point = kf_ie.get_x();
                ie_theta_ins = Eigen::Vector2d(state_ie_point.theta[0], state_ie_point.theta[1]);
                pos_lid = state_ie_point.pos + ie_R_theta(state_ie_point.theta).transpose() * (state_ie_point.rot * state_ie_point.offset_T_L_I);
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
                    for(int i = 0; i < feats_down_size; i++)
                    {
                        pointBodyToWorld(&(feats_down_body->points[i]), &(feats_down_world->points[i]));
                        feats_down_world->points[i].normal_x = static_cast<float>(map_scan_idx);
                    }
                    ikdtree.Build(feats_down_world->points);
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
                V3D bg_cur(state_ie_point.bg[0], state_ie_point.bg[1], state_ie_point.bg[2]);
                ie_grav_obs.prepareScan(Measures.imu, bg_cur, Measures.lidar_beg_time, Measures.lidar_end_time);

                {
                    bool st_flag = false;
                    double st_disp_m = 0.0, st_max_vel = 0.0, st_mean_gyr_dps = 0.0;
                    int st_n = 0;
                    if (ie_grav_obs.consumeStaticDecisionEvent(st_flag, st_disp_m, st_max_vel, st_mean_gyr_dps, st_n)) {
                        ROS_INFO("[IE] Init start classification at elapsed=%.3fs: static=%d (disp=%.4fm < %.2f, max_vel=%.4fm/s < %.2f, mean_gyr=%.4fdeg/s < %.2f, n_imu=%d)",
                                 Measures.lidar_end_time - first_lidar_time,
                                 st_flag ? 1 : 0, st_disp_m, ie_grav_obs.cfg.init_static_disp_m,
                                 st_max_vel, ie_grav_obs.cfg.init_static_vel_mps,
                                 st_mean_gyr_dps, ie_grav_obs.cfg.init_static_gyr_deg_s, st_n);
                        // PRELOCK_IE3 B4: initialize b_g after t = 1s unified classification
                        auto x_cls = kf_ie.get_x();
                        auto P_cls = kf_ie.get_P();
                        const double dph2rads = (M_PI / 180.0) / 3600.0;
                        const double rads2dph = (180.0 / M_PI) * 3600.0;
                        if (st_flag) {
                            const V3D bg_st = ie_grav_obs.initStaticMeanGyr();
                            const double s_bg = ie_grav_obs.cfg.init_sigma_bg_static_dph * dph2rads;
                            x_cls.bg = vect3(bg_st);
                            P_cls.block<3, 23>(15, 0).setZero();
                            P_cls.block<23, 3>(0, 15).setZero();
                            P_cls(15, 15) = P_cls(16, 16) = P_cls(17, 17) = s_bg * s_bg;
                            P_cls = 0.5 * (P_cls + P_cls.transpose());
                            kf_ie.change_x(x_cls);
                            kf_ie.change_P(P_cls);
                            state_ie_point = x_cls;
                            ie_theta_frozen = false;
                            ie_bg_frozen = false;
                            ROS_INFO("[IE] Static start bg init at elapsed=%.3fs: bg=[%.2f, %.2f, %.2f] dph, sigma_bg=%.1f dph (n_imu=%d)",
                                     Measures.lidar_end_time - first_lidar_time,
                                     bg_st(0) * rads2dph, bg_st(1) * rads2dph, bg_st(2) * rads2dph,
                                     ie_grav_obs.cfg.init_sigma_bg_static_dph, st_n);
                        } else {
                            const double s_bg = ie_grav_obs.cfg.init_sigma_bg_dynamic_dph * dph2rads;
                            x_cls.bg = vect3(Zero3d);
                            P_cls.block<3, 23>(15, 0).setZero();
                            P_cls.block<23, 3>(0, 15).setZero();
                            P_cls(15, 15) = P_cls(16, 16) = P_cls(17, 17) = s_bg * s_bg;
                            if (ie_grav_obs.cfg.init_relevel) {
                                // Dynamic start: absorb any [0,1]s theta into rot/vel (map-invariant) and freeze theta=0 on [1,5)s
                                const Eigen::Vector2d th_1(x_cls.theta[0], x_cls.theta[1]);
                                const M3D R_abs = ie_R_theta(th_1).transpose();
                                Eigen::Quaterniond q_abs(R_abs * x_cls.rot.toRotationMatrix());
                                q_abs.normalize();
                                x_cls.rot = SO3(q_abs);
                                x_cls.vel = vect3(R_abs * V3D(x_cls.vel[0], x_cls.vel[1], x_cls.vel[2]));
                                x_cls.theta = vect2(Eigen::Vector2d::Zero());
                                P_cls.middleRows<3>(12) = R_abs * P_cls.middleRows<3>(12);
                                P_cls.middleCols<3>(12) = P_cls.middleCols<3>(12) * R_abs.transpose();
                                P_cls.middleRows<2>(21).setZero();
                                P_cls.middleCols<2>(21).setZero();
                                P_cls(21, 21) = P_cls(22, 22) = 1e-10;
                                ie_theta_ins = Eigen::Vector2d::Zero();
                                ie_theta_frozen = true;
                            } else {
                                ie_theta_frozen = false;
                            }
                            P_cls = 0.5 * (P_cls + P_cls.transpose());
                            kf_ie.change_x(x_cls);
                            kf_ie.change_P(P_cls);
                            state_ie_point = x_cls;
                            ie_bg_frozen = false;
                            ROS_INFO("[IE] Dynamic start bg init at elapsed=%.3fs: bg=0, sigma_bg=%.1f dph",
                                     Measures.lidar_end_time - first_lidar_time,
                                     ie_grav_obs.cfg.init_sigma_bg_dynamic_dph);
                        }
                    }
                }

                ie_theta_frozen = ie_grav_obs.isThetaFrozen();

                bool ie_relevel_applied_this_scan = false;
                if (ie_grav_obs.consumeInitRelevelTrigger()) {
                    ie_relevel_applied_this_scan = true;
                    auto x_rl = kf_ie.get_x();
                    auto P_rl = kf_ie.get_P();
                    const bool valid_meas = ie_grav_obs.hasValidInitMeas();
                    const double sigma2_init = ie_grav_obs.initRelevelSigma2();
                    const Eigen::Vector3d delta = ie_apply_init_relevel(
                        x_rl, P_rl, ie_grav_obs.initMeasUp(), sigma2_init, ie_grav_obs.cfg.no_theta, valid_meas);
                    kf_ie.change_x(x_rl);
                    kf_ie.change_P(P_rl);
                    state_ie_point = x_rl;
                    ie_theta_ins = Eigen::Vector2d(state_ie_point.theta[0], state_ie_point.theta[1]);
                    ie_theta_frozen = false;
                    const double r2d = 180.0 / M_PI;
                    ROS_INFO("[IE] Init relevel applied at elapsed=%.3fs (valid=%d): delta=[%.4f, %.4f] deg (|delta|=%.4f deg), theta_new=[%.4f, %.4f] deg, sigma_init=%.4f deg, cnt=%d, wsum=%.2f",
                             Measures.lidar_end_time - first_lidar_time, valid_meas ? 1 : 0,
                             delta(0) * r2d, delta(1) * r2d, delta.norm() * r2d,
                             state_ie_point.theta[0] * r2d, state_ie_point.theta[1] * r2d,
                             std::sqrt(sigma2_init) * r2d, ie_grav_obs.initMeasCount(), ie_grav_obs.initMeasWsum());
                }

                const auto ie_pre = kf_ie.get_x();
                const auto ie_Ppre = kf_ie.get_P();
                const V3D innov_pre = ie_grav_obs.isReady()
                    ? V3D(ie_grav_obs.zK() - ie_grav_obs_model(ie_pre, ie_grav_obs.HBaK(), ie_grav_obs.cfg.g_mag))
                    : V3D(V3D::Zero());
                covariance_callbacks = 0;
                kf_ie.update_iterated_dyn_share_ie(LASER_POINT_COV, solve_H_time);

                auto x_post = kf_ie.get_x();
                auto P_post = kf_ie.get_P();
                bool changed_x = false, changed_P = false;
                // PRELOCK_IE3 B3: do NOT overwrite P or x for frozen b_a (only Q_ba=0, H_ba=0)
                // PRELOCK_IE3 B4: hold b_g constant on [0, 1]s until unified classification
                if (ie_bg_frozen) {
                    x_post.bg = vect3(Zero3d);
                    P_post.block<3, 23>(15, 0).setZero();
                    P_post.block<23, 3>(0, 15).setZero();
                    P_post(15, 15) = P_post(16, 16) = P_post(17, 17) = 1e-10;
                    changed_x = true;
                    changed_P = true;
                }
                if (ie_grav_obs.cfg.no_theta || ie_theta_frozen) {
                    x_post.theta = vect2(Eigen::Vector2d::Zero());
                    P_post.block<2, 23>(21, 0).setZero();
                    P_post.block<23, 2>(0, 21).setZero();
                    P_post(21, 21) = P_post(22, 22) = 1e-10;
                    changed_x = true;
                    changed_P = true;
                }
                if (changed_x) kf_ie.change_x(x_post);
                if (changed_P) kf_ie.change_P(P_post);

                state_ie_point = kf_ie.get_x();
                const auto P_final = kf_ie.get_P();
                const Eigen::Vector2d th_post(state_ie_point.theta[0], state_ie_point.theta[1]);
                const V3D t_M_cur(state_ie_point.pos[0], state_ie_point.pos[1], state_ie_point.pos[2]);
                const M3D R_th_post = ie_R_theta(th_post);
                const M3D R_post = state_ie_point.rot.toRotationMatrix();

                // Incremental gravity-frame position integration:
                //   - raw (IE-2 convention): p_W_raw,k = p_W_raw,k-1 + R(theta_k) * dt_M,k
                //   - main (PRELOCK_IE3 output smoothing): theta_out,k LPF with distance constant L,
                //     p_W,k = p_W,k-1 + R(theta_out,k) * dt_M,k
                if (!ie_has_prev_tM) {
                    ie_p_W = t_M_cur;
                    ie_p_W_raw = t_M_cur;
                    ie_theta_out = th_post;
                    ie_t_M_prev = t_M_cur;
                    ie_last_ds = 0.0;
                    ie_has_prev_tM = true;
                } else {
                    const V3D dt_M = t_M_cur - ie_t_M_prev;
                    ie_last_ds = dt_M.norm();
                    ie_p_W_raw += R_th_post * dt_M;
                    if (ie_relevel_applied_this_scan || ie_grav_obs.cfg.output_smooth_L <= 1e-6) {
                        ie_theta_out = th_post;
                    } else {
                        const double alpha = std::min(1.0, ie_last_ds / ie_grav_obs.cfg.output_smooth_L);
                        ie_theta_out += alpha * (th_post - ie_theta_out);
                    }
                    ie_p_W += ie_R_theta(ie_theta_out) * dt_M;
                    ie_t_M_prev = t_M_cur;
                }

                // Map insertion tilt angle: standard IE keeps th_post; IE_level blends ds/L0 toward 0
                if (ie_grav_obs.cfg.map_level && !ie_grav_obs.cfg.no_theta && ie_grav_obs.cfg.map_level_L0 > 1e-3) {
                    const double frac = std::min(1.0, ie_last_ds / ie_grav_obs.cfg.map_level_L0);
                    ie_theta_ins = (1.0 - frac) * th_post;
                } else {
                    ie_theta_ins = th_post;
                }

                // Push gauge-invariant map pose (R(theta)^T * R, t_M) to gravity velocity buffer (Carbon #1)
                ie_grav_obs.observeInitKinematics(
                    t_M_cur,
                    V3D(state_ie_point.vel[0], state_ie_point.vel[1], state_ie_point.vel[2]),
                    Measures.lidar_end_time - first_lidar_time);
                ie_grav_obs.pushPosterior(R_th_post.transpose() * R_post, t_M_cur, Measures.lidar_end_time);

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
                    ie_ba_frozen,
                    effct_feat_num,
                    th_post,
                    ie_p_W,
                    t_M_cur,
                    q_post,
                    V3D(state_ie_point.vel[0], state_ie_point.vel[1], state_ie_point.vel[2]),
                    V3D(state_ie_point.bg[0], state_ie_point.bg[1], state_ie_point.bg[2]),
                    V3D(state_ie_point.ba[0], state_ie_point.ba[1], state_ie_point.ba[2]),
                    P_final,
                    innov_pre,
                    innov_post,
                    ie_last_ds,
                    ie_theta_out,
                    ie_p_W_raw);

                if (covariance_log.is_open()) {
                    const Eigen::AngleAxisd cov_aa(ie_pre.rot.conjugate() * state_ie_point.rot);
                    const Eigen::Vector3d cov_delta = cov_aa.axis() * cov_aa.angle();
                    covariance_log << Measures.lidar_beg_time << "," << Measures.lidar_end_time << "," << Measures.imu.size()
                        << "," << (Measures.imu.empty()?0:Measures.imu.front()->header.stamp.toSec())
                        << "," << (Measures.imu.empty()?0:Measures.imu.back()->header.stamp.toSec())
                        << "," << last_timestamp_imu << "," << covariance_callbacks << "," << effct_feat_num
                        << "," << (effct_feat_num>0?res_mean_last:std::numeric_limits<double>::quiet_NaN());
                    covariance_state_ie(ie_pre, ie_p_W);
                    covariance_state_ie(state_ie_point, ie_p_W);
                    for(int j=0;j<23;j++) covariance_log << "," << ie_Ppre(j,j);
                    for(int j=0;j<23;j++) covariance_log << "," << P_final(j,j);
                    for(int j=0;j<3;j++) covariance_log << "," << cov_delta[j];
                    covariance_log << "\n";
                }

                euler_cur = SO3ToEuler(state_ie_point.rot);
                pos_lid = state_ie_point.pos + R_th_post.transpose() * (state_ie_point.rot * state_ie_point.offset_T_L_I);
                geoQuat.x = state_ie_point.rot.coeffs()[0];
                geoQuat.y = state_ie_point.rot.coeffs()[1];
                geoQuat.z = state_ie_point.rot.coeffs()[2];
                geoQuat.w = state_ie_point.rot.coeffs()[3];
                if (ie_raw_tum_log.is_open() && Measures.lidar_end_time > ie_last_raw_tum_t + 1e-6) {
                    if (std::isfinite(Measures.lidar_end_time) &&
                        std::isfinite(ie_p_W_raw(0)) && std::isfinite(ie_p_W_raw(1)) && std::isfinite(ie_p_W_raw(2)) &&
                        std::isfinite(geoQuat.x) && std::isfinite(geoQuat.y) && std::isfinite(geoQuat.z) && std::isfinite(geoQuat.w)) {
                        char raw_buf[256];
                        std::snprintf(raw_buf, sizeof(raw_buf),
                                      "%.9f %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n",
                                      Measures.lidar_end_time,
                                      ie_p_W_raw(0), ie_p_W_raw(1), ie_p_W_raw(2),
                                      geoQuat.x, geoQuat.y, geoQuat.z, geoQuat.w);
                        ie_raw_tum_log << raw_buf;
                        ie_raw_tum_log.flush();
                        ie_last_raw_tum_t = Measures.lidar_end_time;
                    }
                }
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
    if (ie_raw_tum_log.is_open()) {
        ie_raw_tum_log.flush();
        ie_raw_tum_log.close();
    }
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
