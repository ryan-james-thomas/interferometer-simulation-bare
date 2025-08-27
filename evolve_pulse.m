function Uf = evolve_pulse(dt,rabi,detuning)

U = [0 0;0 0];
Uf = [1,0;0,1];
W = sqrt(4*abs(rabi).^2 + detuning.^2) + eps;
sinc_factor = sin(W*dt/2)./(W*dt/2);
cos_factor = cos(W*dt/2);
for nn = 1:(numel(rabi) - 1)
    U(1,1) = -1i*detuning(nn)*dt/2*sinc_factor(nn) + cos_factor(nn);
    U(1,2) = -1i*rabi(nn)*dt*sinc_factor(nn);
    U(2,1) = -1i*conj(rabi(nn))*dt*sinc_factor(nn);
    U(2,2) = 1i*detuning(nn)*dt/2*sinc_factor(nn) + cos_factor(nn);
    Uf = U*Uf;
end