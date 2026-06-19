% =========================================================================
%                        R A D H A   R A D H A
% =========================================================================
% AUTHOR: TANMAYE YASHODAN HEBLEKAR
% DATE: 24 MAY 2026


function [ELT11, ELT12, ELT21, ELT22, ...
          ELR1, ELR2] = HYPERELASTIC_DMCDM(SF_DISP, ...
                                           ELXY_DISP, ELU, ELV, ...
                                           MATERIAL_FUNCTION)

    
    DISP_PCDS    = SF_DISP.PCDS;
    N_PATHS_DISP = SF_DISP.PCDS0.N_PATHS;
    NPE_DISP     = SF_DISP.PCDS0.NPE;  
    NGP_DISP     = SF_DISP.PCDS0.NGP;  

    ELT11 = zeros(NPE_DISP,NPE_DISP);
    ELT12 = zeros(NPE_DISP,NPE_DISP);
    ELT21 = zeros(NPE_DISP,NPE_DISP);
    ELT22 = zeros(NPE_DISP,NPE_DISP);
    ELR1 = zeros(NPE_DISP,1);
    ELR2 = zeros(NPE_DISP,1);

    % =====================================================================
    % INTEGRATION OVER PATHS OF THE DISPLACEMENT MESH
    % =====================================================================
    
    % LOOP OVER DIRECTIONS
    for DIR = 1:2
        % LEVEL 0 EXTRACTION
        UN    = DISP_PCDS{DIR}.NORMAL; % UNIT-NORMAL
        H     = DISP_PCDS{DIR}.H;      % PATH-TO-CD MAPPING MATRIX
        PATHS = DISP_PCDS{DIR}.PATH;   % ARRAY OF PATH OBJECTS

        % INITIALIZE
        R11 = zeros(N_PATHS_DISP, NPE_DISP);
        R12 = zeros(N_PATHS_DISP, NPE_DISP);
        R21 = zeros(N_PATHS_DISP, NPE_DISP);
        R22 = zeros(N_PATHS_DISP, NPE_DISP);
        A1  = zeros(N_PATHS_DISP, 1);
        A2  = zeros(N_PATHS_DISP, 1);

        % LOOP OVER PATHS IN THE CURRENT RAIL SYSTEM
        for P=1:N_PATHS_DISP
            
            % LEVEL 1 EXTRACTION
            PATH       = PATHS{P};
            DSFL_ARRAY = PATH.DSFL_ARRAY; % NPE x 2 x NGP
            GAUSWT     = PATH.GAUSWT;     % NGP x 1

            % INTEGRATION LOOP
            for NG=1:NGP_DISP
                
                DSFL  = DSFL_ARRAY(:,:,NG);
                JACOB = ELXY_DISP'*DSFL;
                GDSFL = DSFL/JACOB;
                CNST  = JACOB'\UN*(JACOB(1,1)*JACOB(2,2) - ...
                                   JACOB(1,2)*JACOB(2,1))*GAUSWT(NG);

                % COMPUTE DISPLACEMENT GRADIENT
                DUX = dot(ELU,GDSFL(:,1));
                DUY = dot(ELU,GDSFL(:,2));
                DVX = dot(ELV,GDSFL(:,1));
                DVY = dot(ELV,GDSFL(:,2));
                DU  = [DUX, DUY; 
                       DVX, DVY];

                % COMPUTE DEFORMATION MEASURES
                F   = eye(2,2) + DU;
                C   = transpose(F)*F;
                CIN = inv(C);
                FIN = inv(F);
                J   = det(F);

                % COMPUTE TANGENT COEFFICIENTS
                [T11,T12,T21,T22,PK1] = ...
                 MATERIAL_FUNCTION(F,FIN,CIN,J);
                
                % ACCUMULATE PATH-LEVEL TANGENT CONTRIBUTIONS
                R11(P,:) = R11(P,:) + (GDSFL*T11'*CNST)';
                R12(P,:) = R12(P,:) + (GDSFL*T12'*CNST)';
                R21(P,:) = R21(P,:) + (GDSFL*T21'*CNST)';
                R22(P,:) = R22(P,:) + (GDSFL*T22'*CNST)';

                % ACCUMULATE PATH-LEVEL INTERNAL RESIDUAL CONTRIBUTIONS
                PSTR  = PK1*CNST;
                A1(P) = A1(P) + PSTR(1);
                A2(P) = A2(P) + PSTR(2);
            end
        end
        % ELEMENT TANGENT SUBMATRICES
        ELT11 = ELT11 + H*R11;
        ELT12 = ELT12 + H*R12;
        ELT21 = ELT21 + H*R21;
        ELT22 = ELT22 + H*R22;
        % ELEMENT RESIDUAL SUBVECTORS
        ELR1 = ELR1 - H*A1;
        ELR2 = ELR2 - H*A2;
    end
end



