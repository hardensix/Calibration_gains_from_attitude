%%%%%%%%%%%%%可用版本%%%%%%%%%%%%%%
%%%%%%%%%%%%%接收天线的位置与无人机的位置不一致，使用旋转矩阵解决%%%%%%%%%%%%%%
function compute_uav_antenna_gain_from_excel(input_file, output_file, pattern_file)
    % -------------------------------------------------------------------------
    % 输入：Excel 文件路径 (包含 UAV 轨迹数据)
    %       方向图文件路径 (.txt 格式)
    % 输出：Excel 文件路径 (保存转换后数据)
    % -------------------------------------------------------------------------

    % 读取天线方向图数据
    pattern_data = read_antenna_pattern(pattern_file);
    
    % 读取输入的 Excel 文件(UAV的轨迹信息--经度、纬度、高度)
    data = readtable(input_file);

    % 初始化输出表头
    % 输出10个参数
    output_table = table('Size', [height(data), 18], ...
                         'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double','double','double','double','double','double','double'}, ...
                         'VariableNames', {'North', 'East', 'Down', 'd_body_x', 'd_body_y', 'd_body_z', 'Theta_b_deg_int', 'Phi_b_deg_int', 'Distance_m' ,'Waypoint', 'Gain_dBFS','Gain_dB','PathLoss_dB','AUT_dB','AUT_angle','Yaw','Pitch','Roll'});

    % --- 待测天线 (AUT) 位置（固定）---
    aut_lat_deg = 22.7098712;   % 纬度 (deg)
    aut_lon_deg = 108.3990416; % 经度 (deg)
    aut_h_m     = 125.6 + 2.5;       % 椭球高 (m)(待测天线的实际高度：正常地面高度+三脚架架设高度)


    % ========== 新增参数：天线安装角度 ==========
    % 天线相对于机体坐标系的安装角度（固定值）
    antenna_yaw_deg = -90;    % 天线绕Z轴旋转90°
    antenna_pitch_deg = 0;   % 俯仰旋转
    antenna_roll_deg = -45;    % 横滚旋转
    
    antenna_yaw = deg2rad(antenna_yaw_deg);
    antenna_pitch = deg2rad(antenna_pitch_deg);
    antenna_roll = deg2rad(antenna_roll_deg);

    % 对Input_Excel的每一行数据进行处理
    % 无人机的数据data
    % 注意：input_file文件中的roll/pitch/yaw是弧度值
    for i = 1:height(data)
        dBFS        = data.data_dBFS(i);
        uav_lat_deg = data.Latitude(i);
        uav_lon_deg = data.Longitude(i);
        uav_h_m     = data.Altitude(i);
        roll_rad    = data.Roll(i);
        pitch_rad   = data.Pitch(i);
        yaw_rad     = data.Yaw(i);
        

        % 步骤 1: LLA -> ECEF
        [X_aut, Y_aut, Z_aut] = lla2ecef(aut_lat_deg, aut_lon_deg, aut_h_m);
        [X_uav, Y_uav, Z_uav] = lla2ecef(uav_lat_deg, uav_lon_deg, uav_h_m);

        % 步骤 2: ECEF -> NED (以 AUT 为原点)
        [north, east, down] = ecef2ned(X_uav, Y_uav, Z_uav, X_aut, Y_aut, Z_aut, aut_lat_deg, aut_lon_deg);

        % 相对位置矢量（从 AUT 指向 UAV）
        R_ned = [north; east; down];

        % 信号入射方向：从 UAV 看，信号来自 AUT → 方向 = -R_ned（单位化）
        d_ned = -R_ned / norm(R_ned);

        % 步骤 3: NED -> 天线本体系（Antenna Body Frame）
        % 需要两个旋转矩阵的复合：
        % 1. 从NED到机体坐标系（UAV Body Frame）
        % 2. 从机体坐标系到天线坐标系（Antenna Frame

        % 无人机姿态矩阵：NED -> UAV Body
        C_nb_uav = ned_to_body_matrix(yaw_rad, pitch_rad, roll_rad);
       
        
        % 天线安装矩阵：UAV Body -> Antenna Body
        % 注意：这里的安装矩阵表示天线相对于机体的旋转
        C_uav_ant = ned_to_body_matrix(antenna_yaw, antenna_pitch, antenna_roll);
        
        % 复合旋转矩阵：NED -> Antenna Body
        C_nb_ant = C_uav_ant * C_nb_uav;  % 注意乘法顺序
        
        % 转换到天线本体系
        d_body = C_nb_ant * d_ned; % NED转Body坐标系

        % 步骤 4: Body 系方向矢量 -> 球坐标 (θ, φ)
        x = d_body(1);
        y = d_body(2);
        z = d_body(3);

        % 极角 θ ∈ [0, π]：从 +Z 轴测量（0° = 正下方）
        theta_b = acos(z);

        % 方位角 φ ∈ [-π, π]：从 +X 轴（机头）向东测量
        phi_b = atan2(y, x);

        % 将弧度转换为度
        theta_deg = rad2deg(theta_b);
        phi_deg = rad2deg(phi_b);

        % 四舍五入为整数
        theta_deg_int = round(theta_deg);
        phi_deg_int = round(phi_deg);

        % ========== 2. 直接查表获取增益 ==========
        % 查找与整数角度完全匹配的数据点
        idx = find(pattern_data.Theta == theta_deg_int & pattern_data.Phi == phi_deg_int, 1);
        
        if ~isempty(idx)
            % 找到匹配点
            G_dB = pattern_data.Gain_dB(idx);
            G_linear = pattern_data.Gain_linear(idx);
            match_type = "exact";
        else
            % 如果没有精确匹配，查找最接近的点
            % 计算角度差的绝对值
            theta_diff = abs(pattern_data.Theta - theta_deg_int);
            phi_diff = abs(pattern_data.Phi - phi_deg_int);
            
            % 计算综合距离（可以考虑加权）
            distance = sqrt(theta_diff.^2 + phi_diff.^2);
            
            % 找到最小距离的索引
            [~, idx] = min(distance);
            
            G_dB = pattern_data.Gain_dB(idx);
            G_linear = pattern_data.Gain_linear(idx);
            match_type = "closest";
            
            fprintf('  Warning: No exact match for (θ=%d°, φ=%d°). Using closest point: (θ=%d°, φ=%d°)\n', ...
                    theta_deg_int, phi_deg_int, pattern_data.Theta(idx), pattern_data.Phi(idx));
        end
        
        %计算AUT与UAV的距离
        Distance_m = sqrt(north^2 + east^2 + down^2);

        %计算空气中不同下距离的衰减数值，依据弗里斯传播公式
        freq_GHz = 5.8;
        PathLoss_dB = 20*log10(Distance_m) + 20*log10(freq_GHz * 1e9) - 147.55;

        %计算AUT在远场不同位置下的增益数值
        AUT_dB = dBFS - G_dB;

        %计算AUT_angle
        AUT_angle_rad = atan(abs(down) / abs(east));
        AUT_angle = rad2deg(AUT_angle_rad);
       

        % 存储结果到输出表格
        output_table.North(i) = north;
        output_table.East(i) = east;
        output_table.Down(i) = down;
        output_table.d_body_x(i) = d_body(1);
        output_table.d_body_y(i) = d_body(2);
        output_table.d_body_z(i) = d_body(3);
        output_table.Theta_b_deg_int(i) = theta_deg_int;
        output_table.Phi_b_deg_int(i) = phi_deg_int;
        output_table.Distance_m(i) = Distance_m;
        output_table.Waypoint(i) = data.Waypoint(i);
        output_table.Gain_dBFS(i) = data.data_dBFS(i);
        output_table.Gain_dB(i) = G_dB;
        output_table.PathLoss_dB(i) = PathLoss_dB;
        output_table.AUT_dB(i) = AUT_dB;
        output_table.AUT_angle(i) = AUT_angle;
        output_table.Yaw(i)     = data.Yaw(i);
        output_table.Pitch(i)   = data.Pitch(i);
        output_table.Roll(i)    = data.Roll(i);
        
        

        % 打印当前行的结果
        fprintf('Processing row %d/%d: θ=%.2f°(int:%d°), φ=%.2f°(int:%d°), Gain=%.2f dB (%s match)\n', ...
                i, height(data), theta_deg, theta_deg_int, phi_deg, phi_deg_int, G_dB, match_type);
    end

    % 将结果写入新的 Excel 文件
    writetable(output_table, output_file);
    fprintf('Results saved to: %s\n', output_file);
end

function pattern_data = read_antenna_pattern(filename)
    % 读取格式化的方向图数据
    fid = fopen(filename, 'r');
    
    % 跳过表头
    header1 = fgetl(fid);
    header2 = fgetl(fid);
    
    % 读取数据
    raw_data = textscan(fid, '%f %f %f %f %f %f %f %f');
    fclose(fid);
    
    % 提取所需列
    pattern_data.Theta = raw_data{1};
    pattern_data.Phi = raw_data{2};
    pattern_data.Gain_dB = raw_data{3};
    
    % 转换为线性增益
    pattern_data.Gain_linear = 10.^(pattern_data.Gain_dB / 10);
    
    % 详细分析数据
    fprintf('=== 方向图数据分析 ===\n');
    fprintf('总数据点数: %d\n', length(pattern_data.Theta));
    
    % 获取唯一的 Theta 和 Phi 值
    theta_unique = unique(pattern_data.Theta);
    phi_unique = unique(pattern_data.Phi);
    
    fprintf('唯一Theta值数量: %d\n', length(theta_unique));
    fprintf('Theta范围: %.1f° 到 %.1f°\n', min(theta_unique), max(theta_unique));
    
    fprintf('唯一Phi值数量: %d\n', length(phi_unique));
    fprintf('Phi范围: %.1f° 到 %.1f°\n', min(phi_unique), max(phi_unique));
    
    % 显示所有 Phi 值
    fprintf('所有Phi值: ');
    fprintf('%.0f° ', sort(phi_unique));
    fprintf('\n');
    
    % 检查数据完整性
    expected_points = length(theta_unique) * length(phi_unique);
    actual_points = length(pattern_data.Theta);
    
    if expected_points == actual_points
        fprintf('数据构成完整网格: %d × %d = %d 点\n', ...
                length(theta_unique), length(phi_unique), expected_points);
    else
        fprintf('警告: 数据不完整! 期望 %d 点，实际 %d 点\n', ...
                expected_points, actual_points);
    end
    
    % 检查是否有 (55°, 142°) 这个点
    has_point = any(pattern_data.Theta == 55 & pattern_data.Phi == 142);
    fprintf('是否有 (55°, 142°) 点: %s\n', string(has_point));
    
    % 检查最接近的点
    if ~has_point
        theta_diff = abs(pattern_data.Theta - 55);
        phi_diff = abs(pattern_data.Phi - 142);
        distance = sqrt(theta_diff.^2 + phi_diff.^2);
        [min_dist, idx] = min(distance);
        
        fprintf('最接近的点: (θ=%.0f°, φ=%.0f°), 距离: %.2f\n', ...
                pattern_data.Theta(idx), pattern_data.Phi(idx), min_dist);
    end
    
    fprintf('========================\n');
end


% -------------------------------------------------------------------------
% 函数作用：LLA坐标系转换为ECEF坐标系
% 注意事项：
% 1.LLA中的高度是相对于WGS84椭球面的高度，而不是海拔MSL
% 2.GPS_RAW_INT.alt = 来自 GPS 模块的 椭圆高(如 u-blox 的 height);  
% 3.GLOBAL_POSITION_INT.alt = GPS_RAW_INT.alt - geoid_height → MSL 高度
% -------------------------------------------------------------------------
function [X, Y, Z] = lla2ecef(lat_deg, lon_deg, h)
    lat = deg2rad(lat_deg);
    lon = deg2rad(lon_deg);

    a = 6378137.0; %基准椭球体的长半径a
    f = 1 / 298.257223563; %基准椭球体的极扁率f
    e2 = f * (2 - f); %e为椭球偏心率，此表达式说明了偏心率e和极扁率f之间的关系，e2这里表示的是e的平方；此处为了后续的方便表达，直接使用e2代替了e^2

    sin_lat = sin(lat);
    cos_lat = cos(lat);
    N = a / sqrt(1 - e2 * sin_lat^2); %基准椭球体的曲率半径

    X = (N + h) * cos_lat * cos(lon);
    Y = (N + h) * cos_lat * sin(lon);
    Z = (N * (1 - e2) + h) * sin_lat;% (1-e2) = (1-f)^2
end


% -------------------------------------------------------------------------
% 函数作用：ECEF坐标系转换为NED坐标系
% 注意事项：
% 1.NED坐标系以某个参考点作为原点
% 2.X0, Y0, Z0 AUT在ECEF下的坐标点
% 3.lat0_deg, lon0_deg 是AUT的经度以及纬度
% 4.基于lat0_deg, lon0_deg 构造旋转矩阵C_en
% 5.将向量差值乘以旋转矩阵，就可以得到NED坐标(NED)
% -------------------------------------------------------------------------
function [north, east, down] = ecef2ned(X, Y, Z, X0, Y0, Z0, lat0_deg, lon0_deg)
    lat0 = deg2rad(lat0_deg);%
    lon0 = deg2rad(lon0_deg);

    dX = X - X0;
    dY = Y - Y0;
    dZ = Z - Z0;

    slat = sin(lat0); clat = cos(lat0);
    slon = sin(lon0); clon = cos(lon0);

    C_en = [ -slat*clon, -slat*slon,  clat;
             -slon,       clon,       0;
             -clat*clon, -clat*slon, -slat ];

    ned_vec = C_en * [dX; dY; dZ];
    north = ned_vec(1);
    east  = ned_vec(2);
    down  = ned_vec(3);
end



% -------------------------------------------------------------------------
% 函数作用：NED坐标系转换为Body坐标系(内旋)
% 注意事项：
% 1. 这里是从NED到Body的旋转矩阵，所以是向量在前乘：v_body = C_nb * v_ned
% 2. 旋转顺序Z-Y-X(yaw-pitch-roll): C_nb = R_x(roll)*R_y(pitch)*R_z(yaw)
% 3. 此处的yaw, pitch，roll是弧度制
% -------------------------------------------------------------------------
function C_nb = ned_to_body_matrix(yaw, pitch, roll)

    cy = cos(yaw); 
    sy = sin(yaw);
    cp = cos(pitch); 
    sp = sin(pitch);
    cr = cos(roll); 
    sr = sin(roll);

    C_nb = [ cp*cy,                 cp*sy,                -sp;
             sr*sp*cy - cr*sy,  sr*sp*sy + cr*cy,   sr*cp;
             cr*sp*cy + sr*sy,  cr*sp*sy - sr*cy,   cr*cp ];
end

