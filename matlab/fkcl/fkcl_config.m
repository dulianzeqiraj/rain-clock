function C = fkcl_config()
%FKCL_CONFIG  Constants, calibration targets and paths of the Fushe-Kuqe chloride model.
%
%   C = FKCL_CONFIG() returns a struct used by every fkcl_* function. Edit the
%   paths here if the workbook is not in the repository's data/ folder.
%
%   Units: lengths in km for the plan grid and in m for depths; conductivity and
%   recharge in m/day; chloride in mg/L.
%
%   Author: D. Zeqiraj.  License: MIT (see LICENSE).

    here = fileparts(mfilename('fullpath'));   % .../chloride_fk/matlab
    C.root    = fileparts(here);               % .../chloride_fk
    C.repo    = fileparts(C.root);             % repository root
    C.xlsx    = fullfile(C.repo, 'data', 'Fushe_Kuqe_All_Data.xlsx');
    C.derived = fullfile(C.root, 'derived');   % GLOBE land mask and the shoreline drawn from it
    C.results = fullfile(C.root, 'results');   % draws of the calibration of the chloride study

    % physics
    C.delta   = 0.025;    % (rho_s - rho_f)/rho_f
    C.Cl_f    = 12.92;    % mg/L, freshwater end-member (well 193)
    C.Cl_lim  = 250;      % mg/L, drinking-water chloride guideline
    C.screen  = 40;       % m, screen length for the upper, middle and base samples
    C.dx      = 0.25;     % km, plan grid (same as the field-design model)
    C.gapMax  = 5.0;      % km, western edge farther than this from the sea = inland margin
    C.yCut    = 24.0;     % km, the chloride model covers the coastal sector north of this line
    C.rhoF    = 0.805;    % field cross-facies correlation of the companion study
    C.Apoly   = 349.09;   % km2, aquifer polygon

    % calibration targets (sheet 7 and sheet 5 of the workbook)
    C.obs = struct('area', 0.15, 'area_sd', 0.05, 'hlit', 3.0, 'hlit_sd', 1.0, ...
        'f_sw', 0.047, 'f_c', 0.0186, 'logsd', 0.7, 'cl_ne', 30, 'cl_ne_s', 5);

    % wells 341/503 sample the second aquifer ('shallow' = sensitivity case)
    C.variant = 'second';
end
