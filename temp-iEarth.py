# -*- coding: utf-8 -*-
"""
Created on Wed Jul 20 11:41:38 2022

@author: Duschkopf
"""

% R - radius of Earth [m]
% g_xyz - acceleration of gravity in different systems of axis depending on "earth_mode"
            % % % function [R,g_xyz] = k_Earth(position,  settings_earth)
function [ R,g_xyz ] = iEarth( position,  time,...
                               launchpad,...
                               mode_earth_form,mode_earth_grav,  earth_model,...
                               earth_settings )
%% IN
    % position:
        H   = position(1); % current high (geometrical) above Earth [m]
        fi_g  = position(2); la_g  = position(3);% georraphical latitude and longitude [rad]
    % time - current time since launched [s]
    % launchpad
        fi_g0 = launchpad(1); % initial georraphical latitude [rad]
        la_g0 = launchpad(2);
        Az0 = launchpad(3); % initial azimuth [rad]

        i_to_A = [ -( cos(Az0)*sin(fi_g0)*cos(la_g0) + sin(Az0)*sin(la_g0) ) ( cos(fi_g0)*cos(la_g0) ) ( sin(Az0)*sin(fi_g0)*cos(la_g0) - cos(Az0)*sin(la_g0) )
                   -( cos(Az0)*sin(fi_g0)*sin(la_g0) - sin(Az0)*cos(la_g0) ) ( cos(fi_g0)*sin(la_g0) ) ( sin(Az0)*sin(fi_g0)*sin(la_g0) + cos(Az0)*cos(la_g0) )
                    ( cos(Az0)*cos(fi_g0)                                  ) ( sin(fi_g0)            ) (-sin(Az0)*cos(fi_g0)                                  ) ];
    % mode_earth_form:
        % 0 - flat Earth
        % 1 - spherical Earth
        % 2 - ellipsoidal Earth
    % mode_earth_grav:
        % 0 - uniform field, 0.1 - depends on position on ellipsoidal Earth
        % 1 - stationary field, 1.1 - depends on lalitude on ellipsoidal Earth
        % 2 - nonstationary field with 2nd zonal garmonic, 2.1 - ... with 4th zonal garmonic
        % 3 - nonstationary field ~Siharulidze
    % earth_model:
        omega_earth = earth_model(1); % [1/s] rotational speed of Earth
        a_earth     = earth_model(2); % [m] radius of Earth on equator (semimajor axis)
        R1 = earth_model(3); % conditional radius of Earth [m]
        alpha_earth = earth_model(4); % [1] compression of Earth: alpha = (a-b)/a
        e2_earth = earth_model(5); % [1] eccentricity^2
% % %         omega_earth = 7.2919*10^(-5);
% % %         a_earth     = 6378137.3;
% % %         R1 = 6356767;
% % %         alpha_earth = 0.003352892;
% % %         e2_earth = 0.0066943662;
    % earth_settings:
        dg = earth_settings(1);
        dR = earth_settings(2);
%% MODEL
    % geometry
        fi_gc = fi_g - e2_earth/(2-e2_earth)*sin(2*fi_g); % [rad] geocentric latitude
    % gravity
        g00 = 9.80665; % [m/s^2] standard acceleration of the gravity force on the surface of spherical Earth
        g01 = 9.78034*( 1 + 0.00528*(sin(fi_gc))^2 ); % [m/s^2] acceleration of the gravity force on the surface of ellipsoidal Earth depending on latitude
        mu = 3986004415*10^5; % [m^3/s^2] Earth's gravity constant
%         mu = 3986004500*10^5; % бурных
            b0_gravity = 398600.5*10^9; % [m^3/s^2] constant of gravity field
            b2_gravity = 0.175552*10^26; % [m^5/s^2] 2nd zonal garmonic
            b4_gravity = 0.1564*10^37; % [m^7/s^2] 4th zonal garmonic
%% FORM
if round(mode_earth_form)==0 % flat Earth
    R = 0;
else
    if round(mode_earth_form)==1 % round Earth
        R = R1;
    else
        if round(mode_earth_form)==2 % ellipsoidal Earth
            R = a_earth*( 1 - alpha_earth*sin(fi_g)^2 ); % [m] current radius of Earth % бурных
            R = a_earth*( ( 1 - e2_earth )/( 1 - e2_earth*cos(fi_g)^2 ) )^0.5; % [m] current radius of Earth (more accurate)
        else
            error('k_Earth: check <earth_form_mode>');
        end
    end
end
R = R + dR;
%% GRAVITY
if mode_earth_grav==0 || mode_earth_grav==0.1 % uniform gravity field
    g = g00; % based on standard 'g'
    if mode_earth_grav==0.1
        g = g01; % depends on lalitude on ellipsoidal Earth
    end
    g_xyz = [ g
              0
              0 ];
else
    if mode_earth_grav==1 || mode_earth_grav==1.1 % stationary (Newton) gravity field
        h_geopotential = R*H/(R-H); % geopotential high [m]
        g = g00*(R/(R+h_geopotential))^2; % depends on distance to spherical Earth
        if mode_earth_grav==1.1
            g = g01*(R/(R+h_geopotential))^2; % depends on lalitude and distance to ellipsoidal Earth
        end
        g_xyz = [ g
                  0
                  0 ];
    else
        if mode_earth_grav==2 || mode_earth_grav==2.1 % nonstationary field including 2nd/4th garmonic
            N_g = a_earth/( 1 - e2_earth*( sin(fi_g) )^2 )^0.5;
                x_g = ( N_g + H )*cos(fi_g)*cos(la_g);
                y_g = ( N_g + H )*cos(fi_g)*sin(la_g);
                z_g = ( N_g + H - N_g*e2_earth )*sin(fi_g);
                    x_A = x_g*cos(omega_earth*time) - y_g*sin(omega_earth*time);
                    y_A = x_g*sin(omega_earth*time) + y_g*cos(omega_earth*time);
                    z_A = z_g;
                    r_A = ( x_A^2 + y_A^2 + z_A^2 )^0.5; % [m] radius vector from the center of Earth
                        g_x_A =-b0_gravity/r_A^3*x_A + 3*b2_gravity/r_A^5*( 5/2*( sin(fi_gc) )^2 - 1/2 )*x_A;
                        g_y_A =-b0_gravity/r_A^3*y_A + 3*b2_gravity/r_A^5*( 5/2*( sin(fi_gc) )^2 - 1/2 )*y_A;
                        g_z_A =-b0_gravity/r_A^3*z_A + 3*b2_gravity/r_A^5*( 5/2*( sin(fi_gc) )^2 - 3/2 )*z_A;
                        if mode_earth_grav==2.1
                            g_x_A =-b0_gravity/r_A^3*x_A + 3*b2_gravity/r_A^5*( 5/2*( sin(fi_gc) )^2 - 1/2 )*x_A - 5*b4_gravity/r_A^7*( 63/8*( sin(fi_gc) )^4 - 25/4*( sin(fi_gc) )^2 + 3/8  )*x_A;
                            g_y_A =-b0_gravity/r_A^3*y_A + 3*b2_gravity/r_A^5*( 5/2*( sin(fi_gc) )^2 - 1/2 )*y_A - 5*b4_gravity/r_A^7*( 63/8*( sin(fi_gc) )^4 - 25/4*( sin(fi_gc) )^2 + 3/8  )*y_A;
                            g_z_A =-b0_gravity/r_A^3*z_A + 3*b2_gravity/r_A^5*( 5/2*( sin(fi_gc) )^2 - 3/2 )*z_A - 5*b4_gravity/r_A^7*( 63/8*( sin(fi_gc) )^4 - 35/4*( sin(fi_gc) )^2 + 15/8 )*z_A;
                        end
                            g_A = [ g_x_A
                                    g_y_A
                                    g_z_A ];
                            g_xyz = i_to_A'*g_A;
        else
            if mode_earth_grav==3 % nonstationary field including 2nd garmonic (Siharulidze)
                q = omega_earth^2*a_earth^3/mu;
                % position
                    dfi0 = 0; % бурных
                    dfi0 = e2_earth/(2-e2_earth)*sin(2*fi_g0); % [rad] difference between geodesic and geocentric lalitude
                    r = R + H; % [m] radius vector in Earth inertial system of axis
                % parameters of spherical Earth
                    R_av = a_earth*(1-alpha_earth/3); % [m] radius
                    g_av = mu/R_av^2; % acceleration of gravity force
                % gravitational acceleration
                    g_r =-g_av*( R_av/r )^2*( 1 + ( R_av/r )^2*( alpha_earth - q/2 )*( 1 - (sin(fi_g))^2) ); % along the radius
                    g_f =-g_av*( R_av/r )^2*( alpha_earth - q/2 )*( R_av/r )^2*sin(2*fi_g); % perpendicular to the radius
                    % in start ststem of axis
                        g_x_i = g_f*cos(dfi0)*cos(Az0) - g_r*sin(dfi0)*cos(Az0);
                        g_y_i = g_f*sin(dfi0)          + g_r*cos(dfi0);
                        g_z_i =-g_f*cos(dfi0)*sin(Az0) + g_r*sin(dfi0)*sin(Az0);
                            g_xyz = [ g_x_i
                                      g_y_i
                                      g_z_i ];
            else
                error('k_Earth: check <earth_grav_mode>');
            end
        end
    end
end
g_xyz = g_xyz*( 1 + dg/100 );
end