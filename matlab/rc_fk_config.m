function C = rc_fk_config()
%RC_FK_CONFIG  Constants and paths of the model of Fushe-Kuqe.
%   C = RC_FK_CONFIG() returns the constants of the areal model (FKCL_CONFIG) with the
%   paths of this repository.

    P = rc_paths();
    C = fkcl_config();
    C.xlsx = fullfile(P.data, 'Fushe_Kuqe_All_Data.xlsx');
    C.derived = fullfile(P.data, 'derived');
    C.results = fullfile(P.data, 'derived');
end
