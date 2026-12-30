% 测试偶极计算函数
clear; close all
File = './water_scf/OUT.RHO.xsf';
r_0 =[0 0.8 0.16331]; 
neutral = 1; edl=0;plot_set=1;charge_fix=2457.12357817531;isovalue=0.5;
%[dip_e1,dip_Z1,Ne1] = mat_dipole(File,r_0,neutral,edl,0);
[dip_value,dip_tot,dip_e,dip_Z,Ne] = isolated_dipole(File,r_0,neutral,charge_fix,plot_set,isovalue);
disp([dip_value,dip_tot,dip_e,dip_Z,Ne]);
