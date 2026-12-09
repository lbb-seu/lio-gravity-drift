# 校园数据集 (`/mnt/nvme/学校数据集`) 审计报告

- 分包数量：13 个，总大小：69.86 GB，总时长：472.4 s (7.87 min)
- 相邻分包时间间隔（秒）：min=0.0000, max=0.0070

## 话题总览
| 话题 | 类型 | 总消息数 | 出现包数 |
| --- | --- | ---: | ---: |
| `/gnss/gga/fix` | `sensor_msgs/NavSatFix` | 4724 | 13 |
| `/hg4930/imu/ine` | `sensor_msgs/Imu` | 47245 | 13 |
| `/mvs_0/image/compressed` | `sensor_msgs/CompressedImage` | 9449 | 13 |
| `/mvs_1/image/compressed` | `sensor_msgs/CompressedImage` | 9449 | 13 |
| `/mvs_2/image/compressed` | `sensor_msgs/CompressedImage` | 9449 | 13 |
| `/mvs_3/image/compressed` | `sensor_msgs/CompressedImage` | 9449 | 13 |
| `/mvs_4/image/compressed` | `sensor_msgs/CompressedImage` | 9449 | 13 |
| `/mvs_5/image/compressed` | `sensor_msgs/CompressedImage` | 9449 | 13 |
| `/ouster/points/relayed` | `sensor_msgs/PointCloud2` | 4725 | 13 |

## 传感器采样（首包）
```json
{
  "lidar": {
    "/ouster/points/relayed": {
      "topic": "/ouster/points/relayed",
      "msg_type": "sensor_msgs/PointCloud2",
      "frame_id": "os_sensor",
      "header_s": 1751273668.0289638,
      "record_s": 1751273668.0570931,
      "record_minus_header_s": 0.02812933921813965,
      "width": 2048,
      "height": 128,
      "point_step": 48,
      "fields": [
        [
          "x",
          0,
          7
        ],
        [
          "y",
          4,
          7
        ],
        [
          "z",
          8,
          7
        ],
        [
          "intensity",
          16,
          7
        ],
        [
          "t",
          20,
          6
        ],
        [
          "reflectivity",
          24,
          4
        ],
        [
          "ring",
          26,
          4
        ],
        [
          "ambient",
          28,
          4
        ],
        [
          "range",
          32,
          6
        ]
      ],
      "time_field_sample": {
        "name": "t",
        "datatype": 6,
        "min": 48360.0,
        "max": 99784416.0
      }
    }
  },
  "imu": {
    "/hg4930/imu/ine": {
      "frame_id": "hg_imu",
      "samples_3s": 301,
      "rate_hz": 100.00009536752259,
      "orientation_cov0": 0.0,
      "mean_acc": [
        -0.2462135918710715,
        -0.025699835681190955,
        9.785910742623466
      ],
      "acc_norm_mean": 9.789086872622997,
      "mean_gyr_rad_s": [
        0.00024271317398865918,
        6.276687604482214e-05,
        6.945186221227205e-05
      ],
      "mean_gyr_deg_s": [
        0.013906440501774604,
        0.0035962770905890976,
        0.003979298584087313
      ],
      "header_minus_record_median_s": 0.0024328231811523438
    }
  },
  "tf": []
}
```

## GNSS / 轨迹统计
```json
{
  "/gnss/gga/fix": {
    "valid_fixes": 4724,
    "status_counts": {
      "4": 2097,
      "5": 2304,
      "1": 323
    },
    "path_2d_m": 683.3316497790311,
    "path_3d_m": 736.7920410716034,
    "span_east_m": 206.33315084766343,
    "span_north_m": 250.44517719857276,
    "elev_min_m": -5.394784545891547,
    "elev_max_m": 4.437198209702782,
    "elev_span_m": 9.831982755594328,
    "end_to_start_2d_m": 250.47806866828932
  }
}
```
