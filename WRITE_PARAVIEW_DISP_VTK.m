function WRITE_PARAVIEW_DISP_VTK(filename, GLXY, NOD, GCU)
% =========================================================================
%                         R A D H A   R A D H A
% =========================================================================
% WRITE_PARAVIEW_DISP_VTK
%
% Purpose:
%   Write displacement solution to a legacy VTK file for ParaView.
%
% Inputs:
%   filename : output file name, e.g., "RESULT.vtk"
%   GLXY     : NNM x 2 nodal coordinates
%   NOD      : NEL x NPE element connectivity
%   GCU      : 2*NNM x 1 global displacement vector
%
% DOF ordering:
%   GCU(1:NNM)       = u-displacements
%   GCU(NNM+1:2*NNM) = v-displacements
%
% Notes:
%   - Writes displacement as vector point data.
%   - Use "Warp By Vector" in ParaView to view deformed shape.
%   - Assumes tensor-product quadrilateral ordering:
%
%       local_id(i,j) = (j-1)*(p+1) + i
%
%     with i,j = 1,...,p+1.
% =========================================================================

    NNM = size(GLXY,1);
    NEL = size(NOD,1);
    NPE = size(NOD,2);

    % Extract displacement components
    U = GCU(1:NNM);
    V = GCU(NNM+1:2*NNM);

    % Detect polynomial order
    p = sqrt(NPE) - 1;

    if abs(p - round(p)) > 1.0e-12
        error('NPE does not correspond to a tensor-product quadrilateral element.');
    end

    p = round(p);

    % ---------------------------------------------------------------------
    % Convert high-order quad elements into Q4 visualization cells
    % ---------------------------------------------------------------------
    CELLS = [];

    for e = 1:NEL

        elem_nodes = NOD(e,:);

        for j = 1:p
            for i = 1:p

                n1_loc = local_id(i,   j,   p);
                n2_loc = local_id(i+1, j,   p);
                n3_loc = local_id(i+1, j+1, p);
                n4_loc = local_id(i,   j+1, p);

                q4 = [elem_nodes(n1_loc), ...
                      elem_nodes(n2_loc), ...
                      elem_nodes(n3_loc), ...
                      elem_nodes(n4_loc)];

                CELLS = [CELLS; q4];

            end
        end

    end

    NCELL = size(CELLS,1);

    % ---------------------------------------------------------------------
    % Write legacy VTK file
    % ---------------------------------------------------------------------
    fid = fopen(filename,'w');

    if fid < 0
        error('Could not open file for writing.');
    end

    fprintf(fid, '# vtk DataFile Version 3.0\n');
    fprintf(fid, 'DMCDM hyperelastic displacement result\n');
    fprintf(fid, 'ASCII\n');
    fprintf(fid, 'DATASET UNSTRUCTURED_GRID\n');

    % Points
    fprintf(fid, 'POINTS %d float\n', NNM);

    for a = 1:NNM
        fprintf(fid, '%20.12e %20.12e %20.12e\n', ...
            GLXY(a,1), GLXY(a,2), 0.0);
    end

    % Cells
    % For each quad: first number is 4, followed by zero-based node IDs
    fprintf(fid, '\nCELLS %d %d\n', NCELL, 5*NCELL);

    for c = 1:NCELL
        fprintf(fid, '4 %d %d %d %d\n', ...
            CELLS(c,1)-1, CELLS(c,2)-1, CELLS(c,3)-1, CELLS(c,4)-1);
    end

    % Cell types
    % VTK_QUAD = 9
    fprintf(fid, '\nCELL_TYPES %d\n', NCELL);

    for c = 1:NCELL
        fprintf(fid, '9\n');
    end

    % Point data
    fprintf(fid, '\nPOINT_DATA %d\n', NNM);

    % Displacement vector
    fprintf(fid, 'VECTORS displacement float\n');

    for a = 1:NNM
        fprintf(fid, '%20.12e %20.12e %20.12e\n', ...
            U(a), V(a), 0.0);
    end

    % Displacement magnitude
    fprintf(fid, '\nSCALARS displacement_magnitude float 1\n');
    fprintf(fid, 'LOOKUP_TABLE default\n');

    for a = 1:NNM
        umag = sqrt(U(a)^2 + V(a)^2);
        fprintf(fid, '%20.12e\n', umag);
    end

    fclose(fid);

end


function id = local_id(i,j,p)
% Local tensor-product node numbering
% i = 1,...,p+1
% j = 1,...,p+1

    id = (j-1)*(p+1) + i;

end