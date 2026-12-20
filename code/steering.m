function [a,da] = steering(theta,N)
%STEERING Unnormalised, centred half-wavelength ULA, paper (7)-(8).
% Derivative is with respect to RADIANS, not degrees.
d=( (1:N).'-(N+1)/2 );
a=exp(1i*pi*d*sin(theta));
da=1i*pi*cos(theta)*d.*a;
end
