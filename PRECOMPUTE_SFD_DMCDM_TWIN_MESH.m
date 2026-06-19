% JAI MAHADEV GURUJI KRUPA
% AUTHOR: TANMAYE YASHODAN HEBLEKAR
% DATE: 9 JAN 2026
% ABOUT:
% ======
% PRECOMPUTES PATH AND PATCH INFORMATION FOR DUAL MESH CONTROL DOMAIN
% COMPUTATIONS INSIDE THE ELEMENT SUBROUTINE.

function [PCDS0,PCDS,PATCHES] = ...
          PRECOMPUTE_SFD_DMCDM_TWIN_MESH(GFILE,NGP_PATH,NGP_PATCH, ...
                             XI1D,XI1D_G)
    
    % ELEMENT ORDER
    P   = size(XI1D,2)-1;
    P_G = size(XI1D_G,2)-1; 

    % DUAL MESH VERTEX COORDINATES FOR THE VERTICAL PATHS
    DMPTS_VERT = zeros(P*(P+2),2);
    NODE = 1;
    for I = 1:P
        XI = 0.5 * (XI1D(I) + XI1D(I+1));
        for J = 1:P+2
            if J == 1
                ET = -1;
            elseif J == P+2
                ET = 1;
            else
                ET = 0.5 * (XI1D(J - 1) + XI1D(J));
            end
            DMPTS_VERT(NODE, :) = [XI, ET];
            NODE = NODE + 1;
        end
    end
    
    % DUAL MESH VERTEX COORDINATES FOR THE HORIZONTAL PATHS
    DMPTS_HORI = [DMPTS_VERT(:,2),DMPTS_VERT(:,1)];
    
    % START AND END POINTS FOR EACH PATH
    % BY DESIGN OF OUR NUMBERING SYSTEM, PATH_POINTS ARRAY IS APPLICABLE
    % FOR HORIZONTAL AND VERTICAL RAIL SYSTEMS
    N_PATHS = P*(P+1);
    PATH_POINTS = zeros(N_PATHS,2);
    PATH = 1;
    NODE = 1;
    for I = 1:P
        for J = 1:P+1
            PATH_POINTS(PATH,:) =[NODE,NODE+1];
            PATH = PATH + 1;
            NODE = NODE + 1;
        end
        NODE = NODE + 1;
    end
    
    % MAGIC MATRIX (SPARSE) FOR VERTICAL PATHS
    % ROW - NODE
    % COL - PATH
    % VAL - +/-1
    PP2 = (P+1)*(P+1);
    N_ENTRIES = 2*(P+1)+2*(P-1)*(P+1);
    ROW_INDS = zeros(N_ENTRIES,1);
    COL_INDS = zeros(N_ENTRIES,1);
    VALS = zeros(N_ENTRIES,1);
    NODE = 1;
    M = 1;
    MP_ONE = [-1,1];
    LR_PATHS = 1:P+1:P^2;
    for I = 1:P+1
        for J = 1:P+1
            if J==1
                % NODES ON LEFT EDGE
                ROW_INDS(M) = NODE;
                COL_INDS(M) = I;
                VALS(M) = 1;
                M = M + 1;
            elseif J==P+1
                % NODES ON RIGHT EDGE
                ROW_INDS(M) = NODE;
                COL_INDS(M) = I + (P-1)*(P+1);
                VALS(M) = -1;
                M = M + 1;
            else
                % OTHER NODES
                TEMP = [LR_PATHS(J-1),LR_PATHS(J)];
                for L = 1:2
                    ROW_INDS(M) = NODE;
                    COL_INDS(M) = TEMP(L);
                    VALS(M) = MP_ONE(L);
                    M = M + 1;
                end
            end
            NODE = NODE + 1;
        end
        LR_PATHS = LR_PATHS + 1;
    end
    H_VERT = sparse(ROW_INDS,COL_INDS,VALS);
    
    
    % MAGIC MATRIX (SPARSE) FOR HORIZONTAL PATHS
    % ROW - NODE
    % COL - PATH
    % VAL - +/-1
    ROW_INDS = zeros(N_ENTRIES,1);
    COL_INDS = zeros(N_ENTRIES,1);
    VALS = zeros(N_ENTRIES,1);
    NODE = 1;
    M = 1;
    PM_ONE = [1,-1];
    BT_PATHS = [0,1:P+1:P^2,0];
    for I = 1:P+1
        TEMP = [BT_PATHS(I),BT_PATHS(I+1)];
        for J = 1:P+1
            if(I==1)
                % BOTTOM EDGE NODES
                ROW_INDS(M) = NODE;
                COL_INDS(M) = J;
                VALS(M) = -1;
                M = M + 1;
            elseif(I==P+1)
                % TOP EDGE NODES
                ROW_INDS(M) = NODE;
                COL_INDS(M) = (P-1)*(P+1) + J;
                VALS(M) = +1;
                M = M + 1;
            else
                % OTHER NODES
                for L=1:2
                    ROW_INDS(M) = NODE;
                    COL_INDS(M) = TEMP(L);
                    VALS(M) = PM_ONE(L);
                    M = M + 1;
                end
                TEMP = TEMP + 1;
            end
            NODE = NODE + 1;
        end
    end
    H_HORI = sparse(ROW_INDS,COL_INDS,VALS);


    % ---------------------------------------------------------------------

    % DEFINE THE PATH TEMPLATE
    PATH_TEMPLATE  = struct( ...
                  'SFL_ARRAY',   [],... % SFL VALUES @ GAUSS POINTS
                  'DSFL_ARRAY',  [],... % DSFL VALUES @ GAUSS POINTS
                  'SFL_ARRAY_G', [],... % GUEST SFL VALUES @ GAUSS POINTS
                  'DSFL_ARRAY_G',[],... % GUEST DSFL VALUES @ GAUSS POINTS
                  'GAUSWT',      []);   % GAUSS WEIGHTS (SCALED)

    % NPE FOR GUEST
    PP2_G = (P_G+1)*(P_G+1);

    % CREATE INSTANCES OF THE PATH OBJECT...
    PATHS_VERT = cell(N_PATHS,1); % VERTICAL PATHS
    PATHS_HORI = cell(N_PATHS,1); % HORIZONTAL PATHS

    % FETCH CANONICAL GAUSS POINTS AND WEIGHTS FOR PATH INTEGRALS
    [GAUSPT_CANONICAL,GAUSWT_CANONICAL] = GAUSS(GFILE,NGP_PATH);

    % LOOP OVER HORIZONTAL PATHS...
    for I = 1:N_PATHS
        PATH = PATH_TEMPLATE;

        PATH_PTS = PATH_POINTS(I,:);
        A = DMPTS_HORI(PATH_PTS(1),:);
        B = DMPTS_HORI(PATH_PTS(2),:);
        L = norm((B-A))/2;
        
        SFL_ARRAY  = zeros(PP2, NGP_PATH);
        DSFL_ARRAY = zeros(PP2, 2, NGP_PATH);

        SFL_ARRAY_G  = zeros(PP2_G, NGP_PATH);
        DSFL_ARRAY_G = zeros(PP2_G, 2, NGP_PATH);

        GAUSWT     = zeros(NGP_PATH, 1);

        for N = 1:NGP_PATH
            T = GAUSPT_CANONICAL(N);
            XI = (B-A)/2*T+(B+A)/2;
            
            GAUSWT(N,:)       = GAUSWT_CANONICAL(N)*L;
            [SFL,DSFL]        = SHAPEQP(XI(1),XI(2),P,XI1D);
            [SFL_G,DSFL_G]    = SHAPEQP(XI(1),XI(2),P_G,XI1D_G);

            SFL_ARRAY(:,N)      = SFL;
            DSFL_ARRAY(:,:,N)   = DSFL;
            SFL_ARRAY_G(:,N)    = SFL_G;
            DSFL_ARRAY_G(:,:,N) = DSFL_G;
        end

        PATH.SFL_ARRAY    = SFL_ARRAY;
        PATH.DSFL_ARRAY   = DSFL_ARRAY;
        PATH.SFL_ARRAY_G  = SFL_ARRAY_G;
        PATH.DSFL_ARRAY_G = DSFL_ARRAY_G;

        PATH.GAUSWT       = GAUSWT;

        PATHS_HORI{I} = PATH;
    end

    % LOOP OVER VERTICAL PATHS...
    for I = 1:N_PATHS
        PATH = PATH_TEMPLATE;

        PATH_PTS = PATH_POINTS(I,:);
        A = DMPTS_VERT(PATH_PTS(1),:);
        B = DMPTS_VERT(PATH_PTS(2),:);
        L = norm((B-A))/2;

        SFL_ARRAY  = zeros(PP2, NGP_PATH);
        DSFL_ARRAY = zeros(PP2, 2, NGP_PATH);

        SFL_ARRAY_G  = zeros(PP2_G, NGP_PATH);
        DSFL_ARRAY_G = zeros(PP2_G, 2, NGP_PATH);

        GAUSWT     = zeros(NGP_PATH, 1);

        for N = 1:NGP_PATH
            T = GAUSPT_CANONICAL(N);
            XI = (B-A)/2*T+(B+A)/2;
            
            GAUSWT(N,:)       = GAUSWT_CANONICAL(N)*L;
            [SFL,DSFL]        = SHAPEQP(XI(1),XI(2),P,XI1D);
            [SFL_G,DSFL_G]    = SHAPEQP(XI(1),XI(2),P_G,XI1D_G);

            SFL_ARRAY(:,N)      = SFL;
            DSFL_ARRAY(:,:,N)   = DSFL;
            SFL_ARRAY_G(:,N)    = SFL_G;
            DSFL_ARRAY_G(:,:,N) = DSFL_G;
        end
        PATH.SFL_ARRAY    = SFL_ARRAY;
        PATH.DSFL_ARRAY   = DSFL_ARRAY;
        PATH.SFL_ARRAY_G  = SFL_ARRAY_G;
        PATH.DSFL_ARRAY_G = DSFL_ARRAY_G;

        PATH.GAUSWT       = GAUSWT;

        PATHS_VERT{I} = PATH;
    end

    % PCDS - STORES PRECOMPUTED VECTORS & MATRICES (STRUCTURE BELOW):
    % PCDS{DIR}
    %   .NORMAL
    %   .H
    %   .PATH{P}
    %       .SFL_ARRAY      NPE   x NGP
    %       .DSFL_ARRAY     NPE   x 2 x NGP
    %       .SFL_ARRAY_G    NPE_G x NGP
    %       .DSFL_ARRAY_G   NPE_G x 2 x NGP
    %       .GAUSWT         NGP   x 1

    PCDS{1}.NORMAL = [0;-1];
    PCDS{2}.NORMAL = [1; 0];
    PCDS{1}.H      = H_HORI;
    PCDS{2}.H      = H_VERT;
    PCDS{1}.PATH   = PATHS_HORI;
    PCDS{2}.PATH   = PATHS_VERT;

    % PCDS0 - STORES SCALAR PRECOMPUTED ITEMS
    PCDS0.NPE     = (P+1)*(P+1);
    PCDS0.NPE_G   = (P_G+1)*(P_G+1);
    PCDS0.NGP     = NGP_PATH;
    PCDS0.NGP2    = NGP_PATCH*NGP_PATCH;
    PCDS0.N_PATHS = N_PATHS;
    
     
    % ---------------------------------------------------------------------

    % DEFINE PATCH TEMPLATE
    PATCH_TEMPLATE = struct( ...
                  'SFL_ARRAY',   [],... % SFL VALUES @ GAUSS POINTS
                  'DSFL_ARRAY',  [],... % DSFL VALUES @ GAUSS POINTS
                  'SFL_ARRAY_G', [],... % GUEST SFL VALUES @ GAUSS POINTS
                  'DSFL_ARRAY_G',[],... % GUEST DSFL VALUES @ GAUSS POINTS
                  'GAUSWT',      []);   % GAUSS WEIGHTS (SCALED)
    
    % CREATE INSTANCES OF THE PATCH OBJECT...
    PATCHES = cell(PP2,1);

    % 1D DMPT COORDINATES
    XI_DMPT = DMPTS_HORI(1:P+2); 
    
    % FETCH CANONICAL GAUSS POINTS AND WEIGHTS FOR PATCH INTEGRALS
    [GAUSPT_CANONICAL,GAUSWT_CANONICAL] = GAUSS(GFILE,NGP_PATCH);

    % PRECOMPUTE SOME ITEMS...
    NGP2 = NGP_PATCH*NGP_PATCH; % GAUSS POINTS PER PATCH
    WBAR = reshape(GAUSWT_CANONICAL*GAUSWT_CANONICAL',[NGP2,1]);
    [IPET,IPXI] = meshgrid(GAUSPT_CANONICAL,GAUSPT_CANONICAL);
    GAUSPT2 = [IPXI(:),IPET(:)]; % INTEGRATION POINT COORDINATES
    
    K = 1;
    for I = 1:P+1
        for J = 1:P+1
            PTCH = PATCH_TEMPLATE;
            
            GAUSWT     = zeros(NGP2,1);
            SFL_ARRAY  = zeros(PP2,NGP2); 
            DSFL_ARRAY = zeros(PP2,2,NGP2);

            SFL_ARRAY_G  = zeros(PP2_G, NGP2);
            DSFL_ARRAY_G = zeros(PP2_G, 2, NGP2);

            AH = XI_DMPT(J);
            BH = XI_DMPT(J+1);
            AV = XI_DMPT(I);
            BV = XI_DMPT(I+1);
            
            for NG = 1:NGP2
                T  = GAUSPT2(NG,:);
                XI = (BH-AH)/2*T(1)+(BH+AH)/2;
                ET = (BV-AV)/2*T(2)+(BV+AV)/2;
                [SFL,DSFL]     = SHAPEQP(XI,ET,P,XI1D);
                [SFL_G,DSFL_G] = SHAPEQP(XI,ET,P_G,XI1D_G);
                
                GAUSWT(NG)           = WBAR(NG)*(BH-AH)/2*(BV-AV)/2;
                SFL_ARRAY(:,NG)      = SFL;
                DSFL_ARRAY(:,:,NG)   = DSFL;
                SFL_ARRAY_G(:,NG)    = SFL_G;
                DSFL_ARRAY_G(:,:,NG) = DSFL_G;
            end
            
            PTCH.SFL_ARRAY    = SFL_ARRAY;
            PTCH.DSFL_ARRAY   = DSFL_ARRAY;
            PTCH.SFL_ARRAY_G  = SFL_ARRAY_G;
            PTCH.DSFL_ARRAY_G = DSFL_ARRAY_G;

            PTCH.GAUSWT       = GAUSWT;

            % STORE
            PATCHES{K} = PTCH;

            % GO TO NEXT NODE
            K = K + 1;
        end
    end
  
end