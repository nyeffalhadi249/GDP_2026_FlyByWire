clear; clc;

%% Initialise Model and Controller Variables
MODEL_PARAMS;
CONTROLLER_PARAMS;

%% Initial States
initialVelocity = [U0trim*cos(thetaTrim); 0; -U0trim*sin(thetaTrim)]; % (m/s)
initialPosition = [0; 0; 0]; % (m)
initialAttitude = [0; thetaTrim; 0.001]; % Euler angles (rad)
initialAttitudeQuat = angle2quat(initialAttitude(3), initialAttitude(2), initialAttitude(1))';
initialRotationRate = [0; 0; 0]; % p q r (rad/s)
initialThrottle = thrustTrim / maxThrust * 100;

clc;