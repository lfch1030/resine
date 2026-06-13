filename = sprintf(['figure/Matrix_Error_%s_Med=%s-Cont=%s_', ...
                    'Nvf=%d_Nvc=%d,_T=%g_nt=%d_%s.txt'], ...
                   type_problem, Medium, num2str(Contrast), ...
                    Neig_max, mesh_type(1:4));


fid = fopen(filename, 'w');

nrows = size(Matrix_error, 1);
ncols = size(Matrix_error, 2);

% Encabezado de tabla en LaTeX
fprintf(fid, '\\begin{tabular}{%s}\n','c|cc|cc' );


% Fila de título de bloques
fprintf(fid, '&\\multicolumn{2}{c|}{FD \\%% Error} &\\multicolumn{2}{c}{EI \\%% Error}\\\\\n');

% Fila de nombres de columnas
fprintf(fid, '$L_i$ & $L_w^2$ & $H_{w}^1$ & $L_w^2$ & $H_w^1$\\\\\n');
fprintf(fid, '\\hline \n');


for i = 1:nrows
    % Primera columna como entero
    fprintf(fid, '%d', round(Matrix_error(i,1)));

    % Columnas 2 a (ncols-1) como porcentaje con dos decimales
    for j = 2:ncols-1
        fprintf(fid, ' & %.2f', Matrix_error(i,j));
    end

    % Última columna con \\ al final
    if ncols > 1
        fprintf(fid, ' & %.2f \\\\\n', Matrix_error(i,ncols));
    else
        % Caso raro: solo una columna
        fprintf(fid, ' \\\\\n');
    end
end


fprintf(fid, '\\end{tabular}\n');

fclose(fid);

