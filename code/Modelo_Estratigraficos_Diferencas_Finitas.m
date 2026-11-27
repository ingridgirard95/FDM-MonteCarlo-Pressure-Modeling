% DIFERENCAS FINITAS 2D - CORPO RETANGULAR
% LOGICA CONTROLADA POR INDICES DA MALHA
% PROGRAMADORA: INGRID GIRARD SANCHES
clear; clc; close all;
%% 1. MALHA 2D
xi = 0; xf = 1000; dx = 10;
zi = 0; zf = 1000; dz = 10;
x = xi:dx:xf; nx = length(x);
z = zi:dz:zf; nz = length(z);
h = dx;
[X,Z] = meshgrid(x,z);
%% 2. CORPO RETANGULAR DEFINIDO POR INDICES
% i controla x
% j controla z
i1=31; i2=71; j1=46; j2=71; x1=x(i1); x2=x(i2); z1=z(j1); z2=z(j2);
mask_corpo = false(nz,nx);
mask_corpo(j1:j2, i1:i2) = true;
mask_int = false(nz,nx);
mask_int(j1+1:j2-1, i1+1:i2-1) = true;
mask_borda = mask_corpo & ~mask_int;
%% 3. PARAMETROS FISICOS
g = 9.81;
rho1 = 700; rho2 = 3000; rho3 = 5000; rho4 = 7000;
j3 = j1 - 1; j4 = j3 - 5; z3 = z(j3); z4 = z(j4);
%% 4. CAMPO DE PRESSAO INICIAL
P_rb = zeros(nz,nx);
for j = 1:nz
    for i = 1:nx
        if j <= j4
            P_rb(j,i) = g*rho4*z(j);
        elseif j <= j3
            P_rb(j,i) = g*rho3*z(j);
        elseif j <= j1
            P_rb(j,i) = g*rho1*z(j);
        else
            P_rb(j,i) = g*rho2*z(j);
        end
    end
end

P_ini = P_rb;
P_ini(mask_int) = 0;

%% 5. LAPLACE
P_rf = zeros(nz,nx);
P_rf(mask_borda) = P_rb(mask_borda);

max_iter = 30000;
tol = 1e-6;

for it = 1:max_iter

    P_old = P_rf;

    for j = j1+1:j2-1
        for i = i1+1:i2-1

            P_rf(j,i) = 0.25*( ...
                P_old(j+1,i) + P_old(j-1,i) + ...
                P_old(j,i+1) + P_old(j,i-1) );

        end
    end

    P_rf(mask_borda) = P_rb(mask_borda);

    erro = max(abs(P_rf(mask_int) - P_old(mask_int)));

    if erro < tol
        break
    end
end

%% 6. EQUACAO DE POISSON
P_fonte = zeros(nz,nx);

for j = j1+1:j2-1
    for i = i1+1:i2-1

        d2P_dxdz = ( ...
            P_rf(j+1,i+1) - P_rf(j+1,i-1) - ...
            P_rf(j-1,i+1) + P_rf(j-1,i-1) ) / (4*dx*dz);

        P_fonte(j,i) = d2P_dxdz;

    end
end

P_ri = zeros(nz,nx);
P_ri(mask_borda) = 0;

for it = 1:max_iter

    P_old = P_ri;

    for j = j1+1:j2-1
        for i = i1+1:i2-1

            P_ri(j,i) = 0.25*( ...
                P_old(j+1,i) + P_old(j-1,i) + ...
                P_old(j,i+1) + P_old(j,i-1) - ...
                h^2*P_fonte(j,i) );

        end
    end

    P_ri(mask_borda) = 0;

    erro = max(abs(P_ri(mask_int) - P_old(mask_int)));

    if erro < tol
        break
    end
end

%% 7. CAMPO FINAL
P_final = P_rb;

beta = 0.15;

P_final(mask_corpo) = ...
    P_rf(mask_corpo) + beta*P_ri(mask_corpo);

P_final(P_final < 0) = 0;
