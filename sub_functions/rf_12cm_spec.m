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
spec.pitch_min=spec.wire_od+0.0008;     %0.8 mm plastic between turns
spec.roi_radius=0.060;                  %optimise B1 over the 120 mm imaging sphere (touches the inner wall)
spec.num_breaks=3;                      %equal shares of the loop: the port network + 2 caps in the winding (2 x 1206 in parallel each)
spec.caps_stacked=false;                %false: the two 1206 side by side (pocket 3.6 wide, needs room between turns); true: stacked (1.6 wide)
spec.cap_Q=2000;                        %assumed Q of the tuning capacitors at f0 (C0G 1206: ~1000-5000)
%return: the same wire in a slot directly under the turns along the seam, enamel touching the turns over it
spec.return_type='under';
end
