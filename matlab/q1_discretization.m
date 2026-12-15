%% State-space model
clear ; clc; close all;

% G(s) - continuous model
s = tf ('s') ;
G = 1 / ( s ^2 * ( 0.1 * s + 1) );

sysc = ss ( G ) ;
[A , B , C , D ] = ssdata ( sysc ) ;

% display continuous model
sysc
damp(sysc)

% discrete model
Ts = 0.04;
sysd = c2d(sysc, Ts, 'zoh');
[Phi, Gamma, Cd, Dd] = ssdata(sysd);

% display discrete model
Phi
Gamma
Cd
Dd