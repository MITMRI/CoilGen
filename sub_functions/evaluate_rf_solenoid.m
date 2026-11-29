function r=evaluate_rf_solenoid(g,spec)
%EVALUATE_RF_SOLENOID  B1 field, inductance, resistance at the Larmor frequency
%and the capacitor values of an RF solenoid built by build_rf_solenoid_path.
w=2*pi*spec.f0;
r.f0=spec.f0;

%--- field at 1 A: wire + return (a foil return is 5 filaments of 1/5 A) ---
A=g.wire(:,1:end-1)'; B=g.wire(:,2:end)'; I=ones(size(A,1),1);
for i=1:numel(g.strip_filaments)
f=g.strip_filaments{i};
%strip runs from bottom to top (current flows up it back to the feed)
A=[A; f(:,1:end-1)']; B=[B; f(:,2:end)']; I=[I; ones(size(f,2)-1,1)/numel(g.strip_filaments)]; %#ok<AGROW>
end
B0=biot_savart(A,B,I,[0 0 0]);
r.B1_centre_T_per_A=hypot(B0(2),B0(3));
d=[0.080 0.100 0.110 0.116 0.120];
r.sphere_d=d; r.spread=zeros(size(d)); r.dev_min=r.spread; r.dev_max=r.spread;
for i=1:numel(d)
P=sphere_points(d(i)/2);
Bp=biot_savart(A,B,I,P);
b=hypot(Bp(:,2),Bp(:,3));                       %perpendicular to B0 (x)
r.spread(i)=(max(b)-min(b))/(max(b)+min(b));
r.dev_min(i)=min(b)/r.B1_centre_T_per_A-1; r.dev_max(i)=max(b)/r.B1_centre_T_per_A-1;
end

%share of the volume of the largest sphere within +-5 % and +-10 % of the centre
R=d(end)/2; [gx,gy,gz]=ndgrid(linspace(-R,R,41));
Pv=[gx(:) gy(:) gz(:)]; Pv=Pv(vecnorm(Pv,2,2)<=R,:);
Bv=biot_savart(A,B,I,Pv); bv=hypot(Bv(:,2),Bv(:,3))/r.B1_centre_T_per_A-1;
r.vol_within_5=mean(abs(bv)<=0.05); r.vol_within_10=mean(abs(bv)<=0.10);

%--- inductance of the closed loop (wire, then the return, closed through the port) ---
loop=[g.wire g.strip_centre];
solid=isfield(spec,'wire_type') && strcmp(spec.wire_type,'solid');
if solid, rL=spec.wire_bare/2; else, rL=spec.wire_od/2; end
r.L_H=wire_inductance(loop,rL,'closed',true,'segment_length',0.003);

%--- resistance at f0, 20 C: skin and proximity (wire_ac_resistance) ---
rho=1.724e-8; mu0=4*pi*1e-7;
delta=sqrt(rho/(pi*spec.f0*mu0));
foil=strcmp(g.return_type,'strip');
if solid
%the return is the same wire: evaluate the whole loop (proximity from all of it)
ac=wire_ac_resistance(loop,struct('type','solid','radius',spec.wire_bare/2),spec.f0,20);
frac=g.wire_length/(g.wire_length+g.strip_length);
r.R_wire_dc=ac.R_dc*frac; r.R_wire_ac=ac.R_ac*frac;
r.R_strip=ac.R_ac*(1-frac);
else
litz_model=struct('type','litz','radius',spec.litz_strand_radius,'num_strands',spec.litz_strands, ...
    'bundle_radius',spec.wire_od/2*0.9,'lay_factor',spec.litz_lay_factor);
ac=wire_ac_resistance(g.wire,litz_model,spec.f0,20);
r.R_wire_dc=ac.R_dc; r.R_wire_ac=ac.R_ac;
r.R_strip=r.R_wire_ac/g.wire_length*g.strip_length;   %return of the same litz
end
if foil
wst=g.options.strip_width_mm*1e-3;
r.R_strip=rho*g.strip_length/(2*wst*delta)*1.3;  %both faces, +30 % for edge crowding
end
r.R_ac=r.R_wire_ac+r.R_strip;
r.Q_unloaded=w*r.L_H/r.R_ac;
r.B1_uT_per_sqrtW=r.B1_centre_T_per_A/sqrt(r.R_ac)*1e6*sqrt(2);  %peak B1 for 1 W of coil loss (I peak = sqrt(2 W/R))

%--- with the tuning capacitors: their reactances add up to wL, so they add wL/cap_Q ---
cap_Q=inf; if isfield(spec,'cap_Q'), cap_Q=spec.cap_Q; end
r.cap_Q=cap_Q;
r.R_caps=w*r.L_H/cap_Q;
r.R_total=r.R_ac+r.R_caps;
r.Q_with_caps=w*r.L_H/r.R_total;
r.B1_uT_per_sqrtW_with_caps=r.B1_centre_T_per_A/sqrt(r.R_total)*1e6*sqrt(2);

%--- tuning: num_breaks equal capacitors in series ---
C_total=1/(w^2*r.L_H);
r.C_total_F=C_total;
r.C_break_F=spec.num_breaks*C_total;
r.C_each_F=r.C_break_F/2;                         %two 1206 in parallel per break
r.V_break_per_A=1/(w*r.C_break_F);               %V peak across a break per A peak
end

function P=sphere_points(R)
n=3000; k=(0:n-1)'+0.5;
pol=acos(1-2*k/n); az=pi*(1+sqrt(5))*k;
S=R*[cos(az).*sin(pol) sin(az).*sin(pol) cos(pol)];
[gx,gy,gz]=ndgrid(linspace(-1,1,15)*R);
In=[gx(:) gy(:) gz(:)]; In=In(vecnorm(In,2,2)<0.999*R,:);
P=[S;In];
end
