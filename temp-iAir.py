# -*- coding: utf-8 -*-
"""
Created on Wed Jul 20 11:39:49 2022

@author: Duschkopf
"""

% p  - pressure [Pa]
% ro - density [kg/m^3]
% T  - temperature [K]
% a  - speed of sound [m/s]
% mu - dynamic viscosity [Pa*s]
% nu - kinematic viscosity [m^2/s]
% ka - termal conductivity [W/(m*K)]
function [p,T,ro,a,mu,nu,ka] = iAir(H,  mode_air,air_settings)
% INPUT
    % H - geometrical high [m]
    % mode_air:
        % 0 - standard conditions on Earth
        % 1 - standard atmosphere (GOST 4401-81) depending on atlitude
dT = air_settings(1); % [K]
dro = air_settings(2); % [%]
%% MODEL
% constants
    R = 287.05287; % [Dzh/(K*kg)] gas constant 1/m
    R1 = 8314.32; % [Dzh/(K*kmol)] universal gas constant
    g = 9.80665; % [m/s^2] standard value of gravity force
    mu_0 = 28.964420; % [kg/kmol] molar mass of ait on the sea level
% tabular data (GOST 4401-81)
    % attitude of flight (geometrical high)
        h_tab = [-2000    0    11019 20063 32162 47350 51412 71802 86152 95411    104128 120000 140000 160000    200000 250000]; % [m]
        H_tab = [-2000    0    11000 20000 32000 47000 51000 71000 85000 94000    102450 117777 140000 160000    200000 250000]; % [m]
    % gradient of temperature
        beta_tab = [-6.5    -6.5    0 1 2.8 0 -2.8 -2 0 3    11 11.259 6.8/10 3.97/10 1.75/10 0.57/10]/1000; % [K/m]
    % temperature and pressure
        T_tab    = [301.15    288.15    216.65 216.65 228.65 270.65 270.65 214.65 186.65 186.525    211.752 334.417 559.6 695.6                     854.4 941.9]; % [K]
        p_tab    = [127774    101325    22632 5474.87 868.014 110.906 66.9384 3.95639 0.35 0.07     0.0143661 0.00266618 0.000826375 0.000303620    0.0000853025 0.0000247564]; % [Pa]
%% CORE
if mode_air==0
    T  = 273.15;
        T = T + dT;
    ro = 1.225;
        ro = ro*( 1 + dro/100 );
    p  = 101325;
    p = ro*R*T;
    a = 20.046796*(T)^0.5;
    mu = 0;
    nu = 0;
    ka = 0;
else
    if mode_air==1
        p = 101325; T = 288.15; % initial values
        H_geopot = H*6356767/( H + 6356767 ); % [m] geopotential high
        if H<250000 % 0 - 11000: troposphere, 11000 - 50000: stratosphere, 50000 - 90000: mesosphere, 90000 - 500000: termosphere
            for i=1:1:(length(h_tab)-1)
                if H>=h_tab(i)
                    if H<h_tab(i+1)
                        T = T_tab(i) + beta_tab(i)*( H_geopot - H_tab(i) );
                            T = T + dT;
                        if H_geopot>100000
                            T = 1806.65;
                                T = T + dT;
                        end
                        if beta_tab(i)==0
                            p = p_tab(i)*exp( -g*( H_geopot - H_tab(i) )/(R*T) );
                        else
                            p = p_tab(i)*( ( 1 + beta_tab(i)*( H_geopot - H_tab(i) )/T_tab(i) )^( -g/(R*beta_tab(i)) ) );
                        end
                    end
                end
            end
            ro = p*mu_0/(R1*T);
                ro = ro*( 1 + dro/100 );
            a = 20.046796*(T)^0.5;
            mu = 1.458*10^(-6)*T^1.5/(T + 110.4);
            nu = mu/ro;
            ka = 2.648151*10^(-3)*T^1.5/( T + 254.4*10^(-12/T) );
        else % 90000 - 500000: termosphere, 500000 - 3000000 - exosphere
            disp('k_Air: atmosphere does not exist at H > 250000 [m]');
            T = 0;
            p = 0;
            ro = 0;
            a = 0;
            mu = 0;
            nu = 0;
            ka = 0;
        end
    else
        error('k_Air: check air_mode');
    end
end