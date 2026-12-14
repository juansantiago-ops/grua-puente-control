%% Inicializacion para Simulink - Actividad 2
simulacion_grua_puente_v3;   % Carga parametros, plantas y Tx_casc en Workspace

% Vectores de Gz(s) para los bloques Transfer Fcn del eje vertical
num_Gz = Kmz;
den_Gz = [tau_z, 1, 0];

% Modelo reducido de 2do orden dominante de Tx_casc (polos -1.200 +- j1.622)
wn_dom   = sqrt(1.2002^2 + 1.6217^2);
num_xdom = wn_dom^2;
den_xdom = [1, 2*1.2002, wn_dom^2];

disp('Variables de la parte 1 + vectores de Simulink cargados.');