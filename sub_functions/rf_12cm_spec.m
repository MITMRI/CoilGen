function spec=rf_12cm_spec()
%Specification of the 12 cm Halbach RF solenoid (see designs/rf_12cm/README.md)
spec.B0=0.072;                          %T, along x
spec.f0=42.577478e6*spec.B0;            %Hz, 1H Larmor frequency
spec.former_id=0.120; spec.former_od=0.130;
%wire: 14 AWG heavy build magnet wire, the same as the 12 cm gradient coils (NEMA MW1000)
spec.wire_type='solid';
spec.wire_name='14 AWG heavy build magnet wire';
spec.wire_bare=1.628e-3;                %copper diameter
spec.wire_od=1.732e-3;                  %max diameter over the enamel
spec.a=spec.former_od/2-spec.wire_od/2; %turn radius: wire flush with the outer surface
%hand-windable (the wire has kinks; it is glued in segments as it is wound): grooves twice the wire, 1 mm of
%plastic between them, every bend at least 8 mm radius (0.3 in = 7.62 is the tightest that winds)
spec.groove_w=2*spec.wire_od;
spec.pitch_min=spec.groove_w+0.0010;    %4.46 mm between turn centres
spec.bend_min=0.008;
spec.roi_radius=0.060;                  %optimise B1 over the 120 mm imaging sphere (touches the inner wall)
spec.num_breaks=3;                      %equal shares of the loop: the port network + 2 caps in the winding (2 non-magnetic case 1111 C0G in parallel each)
spec.caps_stacked=false;                %false: the two case 1111 parts side by side (pocket 7.0 wide x 8 long x 2.3 deep, mri_cad rf.cap_pocket_*); true: stacked
spec.cap_Q=2000;                        %assumed Q of the tuning capacitors at f0 (C0G: ~1000-5000)
%return: the same wire in a slot directly under the turns along the seam, enamel touching the turns over it
spec.return_type='under';
end
