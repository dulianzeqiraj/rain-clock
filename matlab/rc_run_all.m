function rc_run_all()
%RC_RUN_ALL  Every calculation of the paper.
%   RC_RUN_ALL runs the calculations in the order in which the results are needed and draws
%   the figures. The random streams have fixed seeds. The Monte Carlo solutions take most of
%   the time.

    % test aquifer
    rc_e1_mc(0.1, 600, 15);             % random recharge, transient flow and transport
    rc_e1_mc(1e-3, 600, 15);
    rc_e1_det();                        % percentiles from one run (Section 3.4, Figs. 1 and 3)
    rc_e2_heads();                      % heads under deterministic series (Section 3.2)
    rc_e3_storage();                    % storage and the accumulated flow (Fig. 2)
    rc_e3_rain();                       % the sample of rain behind Fig. 2a
    rc_e5_theta();                      % sampling error of the variance time (Section 2.6)

    % aquifer of Fushe-Kuqe
    rc_fk_rain();                       % recharge of 1981-2025 (Fig. 5)
    rc_fk_heads();                      % heads under deterministic series (Table 3)
    rc_fk_transport();                  % travel times and rain dispersivity (Fig. 6)
    rc_fk_check();                      % outlet, transmissivity, half the conductivity
    rc_fk_mc(600, 100, [1e-3 0.1]);     % wells under random recharge
    rc_fk_param(500);                   % parameters against rain (Fig. 7)
    rc_fk_bands();                      % bands at the wells from one run (Fig. 7)

    rc_tables();                        % Tables 3 and 4
    rc_numbers();                       % numbers of the text against the results
    rc_make_figures();                  % Figs. 1 to 7
end
