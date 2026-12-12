function g=build_rf_windable_path(z,spec,varargin)
%BUILD_RF_WINDABLE_PATH  Hand-windable path of the variable-pitch RF solenoid
%(m, magnet frame: x = B0, z = bore, theta from +x toward +y), in the same
%struct as build_rf_solenoid_path, for evaluate_rf_solenoid.
%
%Rules (the 12 cm coils are wound by hand from 14 AWG heavy build that has kinks,
%and glued in segments as they go): every bend of the centreline at least
%spec.bend_min (geodesic, on the surface), no corners; turns at least
%spec.pitch_min apart (grooves 2 x wire with plastic between them); the wire never
%passes under wire already wound.
%
%Unrolled at the turn radius a: s = a (theta - seam), s = 0 on the seam.
%  - Each turn k is a ring at z(k). It steps to the next in a jog across the seam,
%    raised cosine in z over the arc jog_mm (long enough that the largest step
%    keeps the bend radius).
%  - Port at the +z end: the wire comes down at s_lead and turns into the first
%    ring with an arc of radius bend_min (no corner); the return comes up beside
%    it at s_ret.
%  - At the -z end the last ring turns down (arc), makes a U turn below the coil
%    and becomes the return, at s_ret inside the jog window, going up the seam in a
%    slot under all the jogs (enamel touching them). It dives into the slot along
%    those arcs (cosine in depth) and rises again above the first jog to the port.
%  - Winding: lay the return in its slot first, from the port, so every jog goes
%    over it; then wind the rings from the -z end up to the port. (The path is
%    stored from the port down, as before.)
%Options: 'jog_mm' (default: the least that keeps bend_min, at least 30 deg),
%'port_gap_mm' (6), 'rise_mm' (10: the return's rise to the surface above the
%first jog), 'pocket_halfwidth_mm' (2.0), 'pocket_halflength_mm' (4.0),
%'seam_deg' (90).

p=inputParser;
addParameter(p,'jog_mm',[]); addParameter(p,'port_gap_mm',6); addParameter(p,'rise_mm',10);
addParameter(p,'pocket_halfwidth_mm',2.0); addParameter(p,'pocket_halflength_mm',4.0);
addParameter(p,'seam_deg',90); addParameter(p,'step_mm',1.0);
parse(p,varargin{:}); o=p.Results;

a=spec.a; R=spec.bend_min; C=2*pi*a; h=o.step_mm*1e-3;
z=sort(z(:)','descend'); N=numel(z);
dz_max=max([abs(diff(z)) 0]);
Rg=1/sqrt(1/R^2-1/a^2);                 %geodesic radius whose 3D radius on the cylinder is R
%the jogs: long enough for the bend radius at the largest step, and gentle enough that two neighbouring
%jogs at the least pitch keep all but 0.05 mm of it square to the wire
pm=spec.pitch_min; J_pitch=pi*pm/(2*sqrt((pm/(pm-0.00005))^2-1));
J=max([deg2rad(30)*a, pi*sqrt(Rg*dz_max/2), J_pitch]);
if ~isempty(o.jog_mm), J=max(J,o.jog_mm*1e-3); end
Rr=R*a/(a-spec.wire_od)*1.04;           %the return's arcs: R at slot depth, where arcs of the same angle are shorter
s_ret=-J/2+3*Rr;                        %the return: where the U turn below the last ring ends
if s_ret>J/2-0.002, error('jog window too short for the return'); end
s_lead=max(s_ret+o.port_gap_mm*1e-3,J/2-R);  %the wire coming down from the port (its arc ends clear of the jog window)
s_ring1=s_lead+R;                       %where the first ring starts (after the lead's arc)

S=[]; Z=[]; part=[];                    %part: 1 ring, 2 jog, 3 lead / end arcs
%--- top lead: from the port down, arc into the first ring
%where the first jog (1 -> 2) passes over the return: the return rises to the surface above it
if N>1
tj=(s_ret+J/2)/J; z_x=z(1)+(z(2)-z(1))*(1-cos(pi*tj))/2;
else
z_x=z(1)-R;
end
z_r0=z_x+spec.wire_od*1.5;              %clear of the jog's wire (stack distance): start rising
zt=max(z(1)+R+0.002,z_r0+o.rise_mm*1e-3);   %port height
add(s_lead*[1 1],[zt z(1)+R],3);
ph=linspace(pi,3*pi/2,arcn(R*pi/2));
add(s_lead+R+R*cos(ph),z(1)+R+R*sin(ph),3);
%--- rings and jogs
for k=1:N
if k==1, s0=s_ring1; else, s0=J/2; end
s1=C-J/2;
add(linspace(s0,s1,max(2,ceil((s1-s0)/h)+1)),z(k),1);
if k<N
t=linspace(0,1,max(3,ceil(J/h)+1)); sm=(1-cos(pi*t))/2;
add(C-J/2+J*t,z(k)+(z(k+1)-z(k))*sm,2);
end
end
keep=[true hypot(diff(S),diff(Z))>1e-9]; S=S(keep); Z=Z(keep); part=part(keep);
th=S/a; wire=[a*cos(th);a*sin(th);Z];

%--- the return: from the end of the last ring (s = C - J/2, heading +s):
%arc down (right) to heading -z, U turn (left) to heading +z at s_ret, up the seam
s_e=C-J/2-C;                            %same place, as an s near the seam (negative)
ph1=linspace(pi/2,0,arcn(Rr*pi/2));     %centre (s_e, z_N - Rr)
rs=s_e+Rr*cos(ph1); rz=z(N)-Rr+Rr*sin(ph1);
%the U turn: from (s_e+Rr, z_N-Rr) heading -z, turning left, ending heading +z at s_ret
ru=(s_ret-(s_e+Rr))/2;
cu=[s_e+Rr+ru, z(N)-Rr];
ph2=linspace(pi,2*pi,arcn(ru*pi));
rs=[rs cu(1)+ru*cos(ph2)]; rz=[rz cu(2)+ru*sin(ph2)];
n_dive=numel(rs);                       %the dive happens along these two arcs
%up the seam to the port
zr=[z(N)-Rr zt];
nz=max(2,ceil((zr(2)-zr(1))/h)+1);
rs=[rs s_ret*ones(1,nz)]; rz=[rz linspace(zr(1),zr(2),nz)];
keep=[true hypot(diff(rs),diff(rz))>1e-9]; rs=rs(keep); rz=rz(keep);
n_dive=sum(keep(1:n_dive));
%depth: flush at the start, slot depth after the dive, rising over rise_mm after the first jog
r_slot=a-spec.wire_od-0.00005;          %enamel touching the jogs over it
L=[0 cumsum(hypot(diff(rs),diff(rz)))];
Ld=L(n_dive);
dep=zeros(size(L));                     %0 flush .. 1 in the slot
m=L<=Ld; dep(m)=(1-cos(pi*L(m)/Ld))/2; dep(~m)=1;
up=rz>z_r0 & L>Ld;
x=min(1,(rz(up)-z_r0)/(o.rise_mm*1e-3));
dep(up)=(1+cos(pi*x))/2;
rr=a-(a-r_slot)*dep;
rt=rs/a;
g.strip_centre=[rr.*cos(rt);rr.*sin(rt);rz];
g.strip_filaments={g.strip_centre};
g.return_radius=r_slot; g.return_type='under'; g.return_depth=a-rr+spec.wire_od/2; %below the OD

g.wire=wire; g.theta=th; g.z=Z; g.part=part; g.z_rings=z;
g.wire_length=sum(vecnorm(diff(wire,1,2)));
g.strip_length=sum(vecnorm(diff(g.strip_centre,1,2)));
g.z_top=zt; g.z_bottom=min(rz); g.jog=J; g.s_ret=s_ret; g.s_lead=s_lead;
g.feed_theta=[s_ret s_lead]/a; g.strip_theta_end=s_e/a;
o.jog_deg=rad2deg(J/a); g.options=o;

%--- capacitor breaks (as build_rf_solenoid_path): equal shares of the loop; break 1 is the port
s=[0 cumsum(vecnorm(diff(wire,1,2)))];
loop_len=g.wire_length+g.strip_length;
nb=spec.num_breaks;
g.break_s=zeros(1,nb); g.break_xyz=zeros(3,nb); g.break_theta=zeros(1,nb);
g.break_z=zeros(1,nb); g.break_ok=true(1,nb);
tf=mean(g.feed_theta);
g.break_theta(1)=tf; g.break_z(1)=zt; g.break_xyz(:,1)=[a*cos(tf);a*sin(tf);zt];
need_z=o.pocket_halfwidth_mm*1e-3+(spec.pitch_min-spec.groove_w)+spec.groove_w/2;
ring_gap=@(zq) min(abs(z(abs(z-zq)>1e-9)-zq));
cand=find(part==1);
ok=false(size(cand));
pocket=o.pocket_halflength_mm*1e-3;
for i=1:numel(cand)
j=cand(i); sj=S(j);
ok(i)=sj>J/2+pocket+0.003 && sj<C-J/2-pocket-0.003 && ring_gap(Z(j))>=need_z;
end
for b=2:nb
target=(b-1)/nb*loop_len;
okc=cand(ok); [~,i]=min(abs(s(okc)-target)); j=okc(i);
g.break_s(b)=s(j); g.break_theta(b)=mod(th(j),2*pi); g.break_z(b)=Z(j);
g.break_xyz(:,b)=wire(:,j);
end
edges=[g.break_s(2:end) g.wire_length];
g.chunk_length=diff([0 edges]); g.chunk_length(end)=g.chunk_length(end)+g.strip_length;
g.pocket_need_z=need_z;

%--- rotate so the seam is at seam_deg
c=cosd(o.seam_deg); sn=sind(o.seam_deg); Rz=[c -sn 0; sn c 0; 0 0 1];
g.wire=Rz*g.wire; g.strip_centre=Rz*g.strip_centre; g.break_xyz=Rz*g.break_xyz;
g.strip_filaments={g.strip_centre};
r0=deg2rad(o.seam_deg);
g.theta=g.theta+r0; g.break_theta=mod(g.break_theta+r0,2*pi);
g.feed_theta=g.feed_theta+r0; g.strip_theta_end=g.strip_theta_end+r0;
g.seam_theta=r0;

function n=arcn(len)
n=max(3,ceil(len/h)+1);
end
function add(sv,zv,pt)
sv=sv(:)'; zv=zv(:)'; if isscalar(zv), zv=zv*ones(size(sv)); end
S=[S sv]; Z=[Z zv]; part=[part pt*ones(1,numel(sv))];
end
end
