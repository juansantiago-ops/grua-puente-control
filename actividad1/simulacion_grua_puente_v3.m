%% ========================================================================
%  SISTEMAS DE CONTROL I - UNET
%  Tema 1: Grua Puente con Cuerda Flexible (Modelo SIMO + Eje Z)
%  Integrantes: Daniela Vivas (31.507.114), Juan Santiago (30.964.840)
% =========================================================================
clear; clc; close all;

%% 1. Parametros fisicos nominales de diseno (Tabla 2 del informe)
M       = 0.35;      % Masa equivalente del carro [kg]
m       = 0.12;      % Masa de la carga suspendida [kg]
l0      = 0.20;      % Longitud constante de cuerda en traslado [m]
g       = 9.81;      % Aceleracion de la gravedad [m/s^2]
rp      = 0.00637;   % Radio primitivo de la polea de transmision [m]
b_eq    = 1.45;      % Amortiguamiento equivalente eje X [N*s/m]
b_theta = 0.004;     % Amortiguamiento pendular [N*m*s/rad]
Km      = 0.85;      % Ganancia electromecanica motor horizontal [N/V]
Kmz     = 0.018;     % Ganancia motor de izaje eje Z [(m/s)/V]
tau_z   = 0.06;      % Constante de tiempo eje Z [s]

%% 2. Polinomio caracteristico y Funciones de Transferencia (Ec. 26-32)
Delta = [ M*l0, ...
          b_eq*l0 + (M + m)*(b_theta/(m*l0)), ...
          (M + m)*g + (b_eq*b_theta)/(m*l0), ...
          b_eq*g ];

num_Gx  = Km * [l0, b_theta/(m*l0), g];
den_Gx  = conv([1, 0], Delta);
num_Gth = [-Km, 0];
den_Gth = Delta;

Gx  = tf(num_Gx, den_Gx);          % Canal SISO 1: X(s)/Vx(s)
Gth = tf(num_Gth, den_Gth);        % Canal SISO 2: Theta(s)/Vx(s)
Gz  = tf(Kmz, [tau_z, 1, 0]);      % Canal Izaje:  Z(s)/Vz(s)

disp('--- Funciones de Transferencia (Lazo Abierto) ---');
Gx, Gth, Gz
disp('Ceros de Gx(s):'); disp(zero(Gx));
disp('Polos de Gx(s):'); disp(pole(Gx));
disp('Polos de Gz(s):'); disp(pole(Gz));

%% 3. Analisis en Lazo Abierto (Impulso, Escalon y Rampa - Figura 4)
t_ol   = (0:0.002:6)';
u_ramp = t_ol;

[x_imp, ~]  = impulse(Gx, t_ol);   [th_imp, ~]  = impulse(Gth, t_ol);
[z_imp, ~]  = impulse(Gz, t_ol);
[x_step, ~] = step(Gx, t_ol);      [th_step, ~] = step(Gth, t_ol);
[z_step, ~] = step(Gz, t_ol);
[x_rmp, ~]  = lsim(Gx, u_ramp, t_ol);
[th_rmp, ~] = lsim(Gth, u_ramp, t_ol);
[z_rmp, ~]  = lsim(Gz, u_ramp, t_ol);

fprintf('\n--- Verificacion Lazo Abierto ---\n');
fprintf('Impulso: x(inf)=%.3f m | th_min=%.2f deg | th_max=+%.2f deg\n', ...
        x_imp(end), min(rad2deg(th_imp)), max(rad2deg(th_imp)));
fprintf('Impulso: z(inf)=%.3f m | Escalon: th_min=%.2f deg\n', ...
        z_imp(end), min(rad2deg(th_step)));
fprintf('Rampa:   th(inf)=%.2f deg (teorico: %.2f deg)\n', ...
        rad2deg(th_rmp(end)), rad2deg(-Km/(b_eq*g)));

figure('Name', 'Lazo Abierto - Grua Puente', 'Color', 'w');
subplot(3,3,1); plot(t_ol, x_imp, 'b', 'LineWidth', 1.3); grid on;
title('Impulso: x(t)'); ylabel('x [m]');
subplot(3,3,2); plot(t_ol, x_step, 'b', 'LineWidth', 1.3); grid on;
title('Escalon: x(t)');
subplot(3,3,3); plot(t_ol, x_rmp, 'b', 'LineWidth', 1.3); grid on;
title('Rampa: x(t)');

subplot(3,3,4); plot(t_ol, rad2deg(th_imp), 'r', 'LineWidth', 1.3);
grid on; title('Impulso: \theta(t)'); ylabel('\theta [deg]');
subplot(3,3,5); plot(t_ol, rad2deg(th_step), 'r', 'LineWidth', 1.3);
grid on; title('Escalon: \theta(t)');
subplot(3,3,6); plot(t_ol, rad2deg(th_rmp), 'r', 'LineWidth', 1.3);
grid on; title('Rampa: \theta(t)');

subplot(3,3,7); plot(t_ol, z_imp, 'g', 'LineWidth', 1.3); grid on;
title('Impulso: z(t)'); ylabel('z [m]'); xlabel('Tiempo [s]');
subplot(3,3,8); plot(t_ol, z_step, 'g', 'LineWidth', 1.3); grid on;
title('Escalon: z(t)'); xlabel('Tiempo [s]');
subplot(3,3,9); plot(t_ol, z_rmp, 'g', 'LineWidth', 1.3); grid on;
title('Rampa: z(t)'); xlabel('Tiempo [s]');
sgtitle('Respuesta en Lazo Abierto: x(t), \theta(t) y z(t)');

%% 4. Analisis en Lazo Cerrado Horizontal: Unitario vs Cascada (Fig. 5)
s = tf('s');

% 4.1 Realimentacion unitaria simple (Cx = 1, sin lazo angular)
Tx_unit  = minreal(feedback(Gx, 1));
Tth_unit = minreal(Gth * feedback(1, Gx));

% 4.2 Esquema en cascada: Cx=2.2 y PD filtrado Cth=-(2.0+0.8s/(0.02s+1))
Cx  = 2.2;
Cth = -(2.0 + (0.8*s)/(0.02*s + 1));

% Lazo interno anti-balanceo: Vx(s) = u(s) - Cth(s)*Theta(s)
S_int   = feedback(1, Cth * Gth);
Gx_int  = minreal(Gx  * S_int);
Gth_int = minreal(feedback(Gth, Cth));

% Lazo externo de posicion
Tx_casc  = minreal(feedback(Cx * Gx_int, 1));
Tth_casc = minreal(Cx * Gth_int * feedback(1, Cx * Gx_int));

disp('--- Polos Lazo Interno (1 + Cth*Gth = 0) ---'); damp(Gth_int);
disp('--- Polos Lazo Cerrado Unitario ---');          damp(Tx_unit);
disp('--- Polos Lazo Cerrado Cascada ---');           damp(Tx_casc);

t_cl = (0:0.002:8)';
[xu_im, ~] = impulse(Tx_unit, t_cl);     [xc_im, ~] = impulse(Tx_casc, t_cl);
[xu_st, ~] = step(Tx_unit, t_cl);        [xc_st, ~] = step(Tx_casc, t_cl);
[xu_rm, ~] = lsim(Tx_unit, t_cl, t_cl);  [xc_rm, ~] = lsim(Tx_casc, t_cl, t_cl);

[thu_im,~] = impulse(Tth_unit, t_cl);    [thc_im,~] = impulse(Tth_casc, t_cl);
[thu_st,~] = step(Tth_unit, t_cl);       [thc_st,~] = step(Tth_casc, t_cl);
[thu_rm,~] = lsim(Tth_unit, t_cl, t_cl); [thc_rm,~] = lsim(Tth_casc, t_cl, t_cl);

figure('Name', 'Lazo Cerrado Horizontal', 'Color', 'w');
subplot(2,3,1);
plot(t_cl, xu_im, 'r--', t_cl, xc_im, 'b-', 'LineWidth', 1.4);
grid on; title('Impulso: x(t)'); ylabel('x [m]');
subplot(2,3,2);
plot(t_cl, xu_st, 'r--', t_cl, xc_st, 'b-', 'LineWidth', 1.4);
grid on; title('Escalon: x(t)');
legend('Unitario (C_x=1)', 'Cascada (C_x+C_\theta)', 'Location', 'southeast');
subplot(2,3,3);
plot(t_cl, t_cl, 'k:', t_cl, xu_rm, 'r--', t_cl, xc_rm, 'b-', 'LineWidth', 1.4);
grid on; title('Rampa: x(t)');

subplot(2,3,4);
plot(t_cl, rad2deg(thu_im), 'r--', t_cl, rad2deg(thc_im), 'b-', 'LineWidth', 1.4);
grid on; ylabel('\theta [deg]'); xlabel('Tiempo [s]');
subplot(2,3,5);
plot(t_cl, rad2deg(thu_st), 'r--', t_cl, rad2deg(thc_st), 'b-', 'LineWidth', 1.4);
grid on; xlabel('Tiempo [s]');
subplot(2,3,6);
plot(t_cl, rad2deg(thu_rm), 'r--', t_cl, rad2deg(thc_rm), 'b-', 'LineWidth', 1.4);
grid on; xlabel('Tiempo [s]');
sgtitle('Lazo Cerrado Horizontal: Unitario vs. Cascada (C_x + C_\theta)');

%% 5. Lazo Cerrado Eje Vertical Z: Izaje Normal vs Cuidado (Figura 6)
Tz_norm = feedback(60 * Gz, 1);    % Modo normal (Kpz = 60)
Tz_cuid = feedback(30 * Gz, 1);    % Modo izaje cuidado (Kpz = 30, PWM 50%)

[zn_im, ~] = impulse(Tz_norm, t_cl);     [zc_im, ~] = impulse(Tz_cuid, t_cl);
[zn_st, ~] = step(Tz_norm, t_cl);        [zc_st, ~] = step(Tz_cuid, t_cl);
[zn_rm, ~] = lsim(Tz_norm, t_cl, t_cl);  [zc_rm, ~] = lsim(Tz_cuid, t_cl, t_cl);

figure('Name', 'Lazo Cerrado Vertical', 'Color', 'w');
subplot(1,3,1);
plot(t_cl, zn_im, 'b-', t_cl, zc_im, 'g--', 'LineWidth', 1.4);
grid on; title('Impulso: z(t)'); ylabel('z [m]'); xlabel('Tiempo [s]');
subplot(1,3,2);
plot(t_cl, zn_st, 'b-', t_cl, zc_st, 'g--', 'LineWidth', 1.4);
grid on; title('Escalon: z(t)'); xlabel('Tiempo [s]');
legend('Normal (K_{pz}=60)', 'Cuidado (K_{pz}=30)', 'Location', 'southeast');
subplot(1,3,3);
plot(t_cl, t_cl, 'k:', t_cl, zn_rm, 'b-', t_cl, zc_rm, 'g--', 'LineWidth', 1.4);
grid on; title('Rampa: z(t)'); xlabel('Tiempo [s]');
sgtitle('Lazo Cerrado Eje Vertical z(t): Izaje Normal vs. Izaje Cuidado');

%% 6. Resumen numerico automatico (reproduce Tabla 3 del informe)
iu = stepinfo(Tx_unit); ic = stepinfo(Tx_casc);
in = stepinfo(Tz_norm); id = stepinfo(Tz_cuid);

ess_r_u  = b_eq / Km;
ess_r_c  = b_eq / (Cx * Km);
ess_r_zn = 1 / (60 * Kmz);
ess_r_zc = 1 / (30 * Kmz);

% Extraer amortiguamiento del modo pendular (indices alineados desde damp)
[~, zu, p_u] = damp(Tx_unit);
[~, idx_pu]  = max(abs(imag(p_u)));
zeta_pend_u  = zu(idx_pu);

[~, zc, p_c] = damp(Tx_casc);
[~, idx_pc]  = max(abs(imag(p_c)));
zeta_pend_c  = zc(idx_pc);

fprintf('\n============= TABLA 3 VERIFICADA EN MATLAB =============\n');
fprintf('Unitario X | Ts=%.2fs | Tr=%.2fs | Mp=%.2f%% | ess_r=%.2fm\n', ...
        iu.SettlingTime, iu.RiseTime, iu.Overshoot, ess_r_u);
fprintf('           | |th|max=%.2f deg | zeta=%.3f\n', ...
        max(abs(rad2deg(thu_st))), zeta_pend_u);
fprintf('Cascada  X | Ts=%.2fs | Tr=%.2fs | Mp=%.2f%% | ess_r=%.2fm\n', ...
        ic.SettlingTime, ic.RiseTime, ic.Overshoot, ess_r_c);
fprintf('           | |th|max=%.2f deg | zeta=%.3f\n', ...
        max(abs(rad2deg(thc_st))), zeta_pend_c);
fprintf('Normal   Z | Ts=%.2fs | Tr=%.2fs | Mp=%.2f%% | ess_r=%.2fm\n', ...
        in.SettlingTime, in.RiseTime, in.Overshoot, ess_r_zn);
fprintf('Cuidado  Z | Ts=%.2fs | Tr=%.2fs | Mp=%.2f%% | ess_r=%.2fm\n', ...
        id.SettlingTime, id.RiseTime, id.Overshoot, ess_r_zc);
