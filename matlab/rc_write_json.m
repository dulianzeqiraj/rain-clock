function rc_write_json(name, R)
%RC_WRITE_JSON  Write a structure to the folder results.
%   RC_WRITE_JSON(NAME, R) writes R as text in the JSON format to the file NAME.

    P = rc_paths();
    fid = fopen(fullfile(P.res, name), 'w');
    fprintf(fid, '%s', jsonencode(R, 'PrettyPrint', true));
    fclose(fid);
end
