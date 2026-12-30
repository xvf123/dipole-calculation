function [dip_value,dip_tot,dip_e,dip_Z,Ne] = isolated_dipole(File,r_0,neutral,charge_fix,plot_set,isovalue)
%MAT_DIPOLE  基于XSF格式三维电荷密度计算体系电偶极矩
%   本函数读取第一性原理计算输出的XSF格式电荷密度格点文件，自动解析原子坐标
%   与三维电子密度数据，分别计算电子云与离子实的电偶极矩分量。

%   输入参数：
%     File        字符串，XSF格式电荷密度文件的完整路径。文件需同时包含
%                 PRIMCOORD原子坐标段与BEGIN_DATAGRID_3D三维格点数据段，
%                 兼容PWmat、VASP等第一性原理软件转换输出的XSF格点文件。
%     r_0         1×3数值向量，偶极矩计算的参考原点，单位为埃。
%                 对于电中性体系，原点选择不改变总偶极矩的模长，仅影响
%                 三分量的数值；分析界面偶极时推荐取电极表面或体系几何中心。
%     plot_set    整数，取值0、1或2，可视化输出控制。
%                 取0时关闭所有绘图，仅输出数值计算结果；
%                 取1时绘制电荷密度三维散点图，直观展示电荷空间分布；
%                 取2时同时绘制三维散点图与电荷等值面图，等值面默认阈值
%                 为0.2 e/bohr³，可根据体系密度范围在代码内调整。
%     charge_fix  带电体系下，体系总电子数的修正值
%     isovalue    等值面阈值，单位 e/Å³，可自行调整
%
%   输出参数：
%     dip_e       1×3数值向量，电子云贡献的电偶极矩，三分量分别对应
%                 x、y、z方向，输出单位为Debye。
%     dip_Z       1×3数值向量，离子实贡献的电偶极矩，三分量分别对应
%                 x、y、z方向，输出单位为Debye。离子实电荷取对应原子的
%                 SG15赝性价电子数，符号为负。
%     Ne          标量，电荷密度网格积分得到的原始总电子数，即中性修正前的
%                 数值，用于校验网格积分精度与电荷中性修正的幅度。
%
%   核心计算原理：
%     1. 偶极矩定义
%        体系总电偶极矩为电子贡献与离子贡献的矢量和。电子部分通过三维
%        电荷密度的体积分数值积分计算，即每个格点的电荷乘以相对原点的
%        位置矢量再乘以体积元，全域求和得到；离子部分通过各原子坐标与
%        价电子电荷加权求和得到。
%     2. 单位转换
%        代码内置单位转换系数4.8032，将自然单位e·Å转换为常用的偶极矩
%        单位Debye；电荷密度原始单位为e/bohr³，代码内部已完成体积单位
%        向立方埃的转换，无需额外手动换算。
%     3. 电荷中性修正
%        有限平面波网格的数值积分存在系统误差，导致积分总电子数与体系
%        总价电子数不完全一致。开启修正后对电荷密度做整体线性标度，
%        保证体系总电荷为零，是界面偶极定量分析的推荐配置。
%     4. 双电层截断逻辑
%        针对slab体系，沿z方向对电荷密度做平面积分与累积求和，定位
%        累积电荷等于总价电子数的界面边界，剔除真空区的低密度数值噪声，
%        仅针对双电层有效区域计算偶极矩，避免真空区噪声干扰界面偶极的
%        定量结果。
%
%   依赖文件与约定：
%     运行需在Matlab当前工作目录或搜索路径中准备 z_valence_sg15.txt 文件，
%     该文件存储各元素原子序数对应的SG15赝性价电子数，用于计算离子实的
%     有效电荷。代码默认输入坐标单位为埃，电荷密度单位为e/bohr³。
%
%   注意事项：
%     1. 输入XSF文件必须同时包含PRIMCOORD标记的原子坐标段与
%        BEGIN_DATAGRID_3D_XSF_FILE标记的三维格点数据段，缺少任意一段
%        都会导致行定位失败。
%     2. 网格密度直接影响计算精度，截断能越高、格点越密，电子数积分与
%        偶极矩的结果越准确；粗网格下建议强制开启电荷中性修正。
%     3. 函数运行时会在命令行自动打印总电子数、电子偶极矩、离子偶极矩、
%        总偶极矩及其模长，方便快速校验结果合理性。
%     4. 等值面可视化仅用于定性查看电荷分布，定量计算请以输出的数值为准。
%
%   调用示例：
%     % 示例1：全体系偶极计算，开启中性修正，不绘图
%     [dip_ele, dip_ion, Nelec] = mat_dipole('charge.xsf', [0 0 10], 1, 0, 0);
%
%     % 示例2：双电层界面偶极计算，原点取电极表面，开启修正与双电层模式，绘制散点图
%     [dip_ele, dip_ion, Nelec] = mat_dipole('edl_rho.xsf', [0 0 12.5], 1, 1, 1);

%tic
n_see = 150; %第二个子图的分辨率

%% == 读取 ==
fid = fopen(File, 'r');
data = textscan(fid, '%s', 'Delimiter', '\n', 'Whitespace', '');
fclose(fid);
dataCell = data{1}; % 直接获取cell数组

% == 定位 ==
% 一次性定位关键行，避免两次遍历
line_idx = find(contains(dataCell, {'PRIMCOORD','BEGIN_DATAGRID_3D_XSF_FILE', 'END_DATAGRID'}));
line_start = line_idx(2);
line_end = line_idx(3);
line_atom = line_idx(1);
% == 优化数据解析 ==
% 提取num_kpoints（使用sscanf替代str2num）
num_kpoints = sscanf(dataCell{line_start+1}, '%f')';

% 提取晶格矢量（向量化操作）
cell_abc = cellfun(@(x) sscanf(x, '%f')', dataCell(line_start+3:line_start+5), 'UniformOutput', false);
cell_abc = reshape(cell2mat(cell_abc), 3, 3);

num_atom = sscanf(dataCell{line_atom+1}, '%f')';
pos_atom = cellfun(@(x) sscanf(x, '%f')', dataCell(line_atom+2:line_atom+1+num_atom(1)), 'UniformOutput', false);
%pos_atom = reshape(cell2mat(pos_atom), 4, []);
pos_atom = cell2mat(pos_atom);


% 查找价电子数
fid = fopen('z_valence_sg15.txt', 'r');
data = textscan(fid, '%s %f %d');
fclose(fid);
z_values = data{2};     % 数值1（浮点数）
atomic_numbers = data{3}; % 原子序数（整数）
Z_charge=nan(num_atom(1),1);
zk=0;
for k = pos_atom(:,1)'
    zk=zk+1;
    Z_charge(zk,:)=z_values( atomic_numbers==k);
end


% == 优化rho数据读取 ==
data_lines = dataCell(line_start+7:line_end-1);
n_elements = num_kpoints(1)*num_kpoints(2)*num_kpoints(3); %总数据量
rho_data= nan(n_elements,1);%,'single');

% 批量处理数据
start_idx = 1;
for k = 1:size(data_lines, 1)

    rho_perline = sscanf(data_lines{k}, '%f');
    end_idx = size(rho_perline,1) + start_idx - 1;

    rho_data(start_idx:end_idx) = rho_perline;

    start_idx = end_idx + 1;
end


na = repmat( linspace(0,1,num_kpoints(1))', num_kpoints(2),1);
na = repmat( na , num_kpoints(3),1);
nb = reshape(repmat( linspace(0,1,num_kpoints(2)), num_kpoints(1),1) , [],1);
nb = repmat( nb , num_kpoints(3),1);
nc =  reshape( repmat( linspace(0,1,num_kpoints(3)), num_kpoints(1).*num_kpoints(2),1), [],1);

XYZ = na.* cell_abc(1,:) + nb.* cell_abc(2,:) + nc.* cell_abc(3,:) ;
X= XYZ(:,1); Y= XYZ(:,2); Z= XYZ(:,3);

% 查找电荷为零、边界重复计算的数据
del_l = find(rho_data~=0 & na~=1 & nb~=1 & nc~=1 );


if plot_set == 1
    nexttile
    title('charge isosurface')
    bohr2ang = 0.52917706;
    nx = num_kpoints(1); ny = num_kpoints(2); nz = num_kpoints(3);

    % 将一维数据重塑为三维规则网格
    rho_3d = reshape(rho_data ./ bohr2ang^3, nx, ny, nz); % 单位转换为 e/Å³
    X_3d = reshape(X, nx, ny, nz);
    Y_3d = reshape(Y, nx, ny, nz);
    Z_3d = reshape(Z, nx, ny, nz);
    % 直接用原生三维网格画等值面，无需插值
    %isovalue = 0.2; % 等值面阈值，单位 e/Å³，可自行调整
    p = isosurface(X_3d, Y_3d, Z_3d, rho_3d, isovalue);
    patch(p, 'FaceColor', [0.2 0.6 0.9], 'EdgeColor', 'none');
    
    axis equal tight
    camlight
    lighting gouraud
    xlabel('X / Å'); ylabel('Y / Å'); zlabel('Z / Å')

end

% 计算电子贡献  1e = 1.602176634×10^(-19)C  1 Bohr=0.52917706 A   1 e*A = 4.8032 Debye
data_rho=[X(del_l),Y(del_l),Z(del_l),rho_data(del_l)]; % 原数据是e/bohr^3; 1 hartree = 27.2114 eV
%data_rho=[X,Y,Z,rho_data];



% 体积和体积元
Volume = abs(dot(cell_abc(1,:),cross(cell_abc(2,:),cell_abc(3,:))));
d_V = Volume./(num_kpoints(1)-1) ./(num_kpoints(2)-1) ./(num_kpoints(3)-1);

rho_e =data_rho(:,4)  ./(0.52917706^3).*d_V; %电子数分布 %
% 总电子数
Ne = sum(sum(rho_e)); 
%disp(['d_V Ne: ',num2str([d_V Ne])])
if neutral == 1
    %修正电荷密度总量
    %Ne = sum(sum(rho_e));
    rho_e = rho_e./Ne.*sum(Z_charge);
    %disp(['Ne to Z_charge: ',num2str([Ne, sum(Z_charge)]),' 修正电荷总量！'])
else
    rho_e = rho_e./Ne.*sum(charge_fix);
    %disp(['Ne to charge_fix: ',num2str([Ne, sum(sum(rho_e))]),' 修正电荷总量！'])
end


dip_e=sum((data_rho(:,1:3)-r_0).*rho_e)  .*4.8032;
%disp(['ele: ',num2str(dip_e)])

% 计算离子贡献
dip_Z=sum((pos_atom(:,2:4)-r_0).*-Z_charge) .*4.8032;
%disp(['ion: ',num2str(dip_Z)])

% 总电偶极矩
dip_tot = dip_e+dip_Z;
dip_value = sqrt(sum(dip_tot.^2));
%disp(['tot: ',num2str(dip_tot),' ; absolute value: ',num2str(dip_value)])

%toc



end