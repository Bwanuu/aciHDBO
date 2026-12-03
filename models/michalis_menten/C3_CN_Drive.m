function E_cell = C3_CN_Drive()
%% -----------------------------Introduction-------------------------------------%


%% -----------------------------Model introduction-------------------------------------%

% 1. All initial environments have been set by default in the "C3_CN_Drive.m" file. The initial concentrations of metabolites and parameters (initial values of Vmax, Km and Ki) were defined in the "C3_CN_Ini.m" file. All rate equations of reactions were constructed in the file "C3_CN_MB.m".
% 
% 2. Running the file "C3_CN_Drive.m" will directly start this model, and there is no need to import any parameters.
% 
% 3. Users can shift the environment parameters (CO2, O2 levels, and irradiance) in the "Environmental conditions" box in the "C3_CN_Drive.m" file.
% 
% 4. Users can shift biochemical parameters such as Vmax, Km, Ki in the "Parameters manipulation" box in the "C3_CN_Drive.m" file.
% 
% 5. Simulation results are stored in the file "WT_C400_L1500.mat". "WT" represents the genotype; "C400" represents the CO2 level (400 ppm); "L1500" represents the light intensity (1500 umol/m2/s). The title will automatically change depending on the conditions set in the "C3_CN_Drive.m" file by users.

%% 

clear global;
close all;
clc;

% coef_list is the optimazed ratio for each Vmax in this model by GA
coef_list = [1.47045474207000,1.83698635568000,1.97034109875000,2.33367554094000,1.15701480871000,1.12806256264000,2.55842845310000,2.16881747082000,0.927821464570000,2.00658668826000,3.04265956720000,1.91721331144000,0.895308485760000,0.790719633750000,1.09860349401000,2.27535058259000,1.88487936725000,2.31345923536000,3.27649384272000,1.69477537440000,2.14368219615000,1.39445324432000,2.51398502550000,2.75752562355000,1.03238935140000,2.07831863565000,2.08949950052000,1.15933560741000,1.24928718824000,1.48249317768000,1.19082262880000,0.772028784820000,1.45308901860000,0.418266888520000,1.00616106528000,2.42701430904000,1.75334675526000,2.09462346126000,1.62133743786000,1.50254825295000,2.16638186310000,2.03896672265000,0.685502662260000,1.13052229605000,1.97266688788000,1.38006389382000,0.698051580600000,0.779104492140000,2.51447920185000,1.52963910090000,1.07405191352000,2.19337254513000,1.63259700456000,0.770492845080000,0.814936439200000,2.22188186385000,1.09840482570000,1.83463527424000,3.27121697232000,0.538122129480000,2.44531946685000,1.11992945032000,0.359454409110000,1.52830499234000,2.35739384291000,0.990831614240000,0.749385524120000,1.08568369401000,2.05194010032000,2.44480033200000,0.674093178000000,2.00812612302000,1.33910815272000,2.11724375996000,0.584708818500000,0.725770382400000,0.988223627550000,1.46527454200000,2.25283294600000,1.95808269564000,1.25946356032000,2.04128735396000,1.70262362816000,0.685722795240000,0.547248419620000,2.39240266160000,1.02148951752000,0.775916805300000,2.08360881855000,2.14470149772000,1.15288202992000,1.69116139764000,0.668561065160000,0.865039267620000,0.501782862150000,2.25194941780000,0.967678536080000,0.754390349510000,2.28302895150000,1.43731148019000,1.37152013292000,0.720509151450000,1.69259267856000,0.985040931640000,1.45084159666000,1.86721048302000,2.68755573970000,0.824411980080000,0.957700000000000,0.925266555620000,2.66258935206000,2.61283494219000,2.70950316120000,1.28136106420000,1.12843926800000,1.39679001672000,0.792979201670000,1.80388469208000,0.995847420780000,2.23648901825000,1.75826755370000,1.13298635608000,0.591616971780000,0.797029450770000,1.49766638913000,1.81806056548000,2.01879833584000,1.48512412720000,0.921719634000000,1.83104242893000,0.995887687550000,0.885710815290000,1.64559334464000,0.872919134750000,2.63614043350000,2.00747088165000,0.777674708850000,1.29355607376000,1.60446921815000,1.02697171400000,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1];

profile on;

%% Environmental conditions
CO2_concentration = 1000; % ppm

CO2_chl_Cc = CO2_concentration/400*0.012;    % CO2 concentration in the chloroplast (mM)

O2_chl_input = 0.2640;                  % O2 concentration in the chloroplast(mM)

Light =1500; % umol/m2/s

[Sub,K,Vmax] = C3_CN_Ini(CO2_chl_Cc,O2_chl_input,Light);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% define the NO3 and NH4 contents outside the cell
Sub(109)	=	25;% mM NO3_out  ;
Sub(110)	=	2;% mM NH4_out  ;


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameters have been optimazed by GA 
% length(Vmax) = 137;% length(K_coef_list) = 433

Vmax=Vmax.*coef_list(1,1:140);
K_coef_list = coef_list(141:end);

% Defining the Genotype name of treatment for storing data
Enzyme_name ='WT';

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameters manipulation

% SBPase and FBPase overexpression
% Vmax(6)	 = 	Vmax(6)*1.5	;	%	V6  FBPase
% Vmax(9)	 = 	Vmax(9)*1.5	;	%	V9  SBPase
% V7  Transketolase
% Vmax(7)	 = 	Vmax(7)*0.9;

% TPT
% Vmax(31)	 = 	Vmax(31)*0.5	;	%	V31
% Vmax(32)	 = 	Vmax(32)*0.5	;	%	V32
% Vmax(33)	 = 	Vmax(33)*0.5	;	%	V33

%  GDCH
%  Vmax(40)	 = 	Vmax(40)/10	;	%	V131  GDCH

%% TK
% Vmax(7)	 = 	Vmax(7)*0.6;	%	V7  Transketolase

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

global OLD_TIME;
global TIME_N;
OLD_TIME = 0;
TIME_N = 1;

time = 40;%100000;

Pathway = 5;
%options = 10^(-4 );
 options= odeset('MaxStep',0.500,'RelTol',10^-4);
 [Tt, d]=ode15s(@(Tt, d) C3_CN_MB(Tt,d,Pathway,Vmax,K,K_coef_list),[0 time],Sub,options);
% [Tt,d] =ode15s(@C3_CN_MB,[0 time],Sub,options,Pathway) ;
global Result;
Result = [Tt,d];

%% plot for Substrates
%substrate_row = 3;substrate_col = 4;
%substrate_number = substrate_row* substrate_col;
%a = fix((size(d,2))/substrate_number);
%for x = 1:a
%    figure;
%    for y = (1+substrate_number*(x-1)):(substrate_number*(x-1)+substrate_number)
%        subplot(substrate_row,substrate_col,y-substrate_number*(x-1));p = plot(Tt,d(:,y),'.');Legends = C3_CN_Title(y,p,1);xlabel('time (s)');ylabel('mM');
%    end
%end

%b = rem((size(d,2)),substrate_number);
%if b~= 0
%    figure;
%    for x = 1:b
%        subplot(1,b,x); p = plot(Tt,d(:,substrate_number*a+x),'.');Legends = C3_CN_Title(substrate_number*a+x,p,1);xlabel('time (s)');ylabel('mM');
%    end
%end

%% plot for flux
%flux_row = 3;flux_col = 4;
%flux_number = flux_row*flux_col;
%global VEL;
%C3_Vel = VEL;
%C3_Vel(:,1) = VEL(:,1);
%i = fix((size(C3_Vel,2)-1)/flux_number);
%for n = 1:i
%    figure;
%    for m = (1+flux_number*(n-1)):(flux_number+flux_number*(n-1))
%        subplot(flux_row,flux_col,m-flux_number*(n-1));p = plot(C3_Vel(:,1),C3_Vel(:,m+1),'.');suc = C3_CN_Title(m,p,2);xlabel('time (s)');ylabel('\mumol m^{-2} s^{-1}');
%    end
%end

%j = rem((size(C3_Vel,2)-1),flux_number);
%if j~=0
%    figure;
%    for m = 1:j
%        subplot(flux_row,flux_col,m); p = plot(C3_Vel(:,1),C3_Vel(:,m+flux_number*i+1),'.'); suc =C3_CN_Title(m+flux_number*i,p,2);xlabel('time (s)');ylabel('\mumol m^{-2} s^{-1}');
%    end
%end

global Gas_exchange_rate;

C3_Gas_exchange_rate = Gas_exchange_rate ;

figure;
plot(C3_Gas_exchange_rate(:,1),C3_Gas_exchange_rate(:,2),'Marker','o','LineStyle','none','MarkerFaceColor',[0.749019622802734 0.749019622802734 0],...
    'MarkerEdgeColor',[0.164705887436867 0.384313732385635 0.274509817361832],...
    'MarkerSize',6,...
    'DisplayName','Total Photosynthetic rate',...
    'Color',[0 0 0]);hold on;
plot(C3_Gas_exchange_rate(:,1),C3_Gas_exchange_rate(:,3),'Marker','o','LineStyle','none','MarkerFaceColor',[0 1 0],'MarkerEdgeColor',[0 1 0],...
    'DisplayName','Photorespiration rate');hold on;
plot(C3_Gas_exchange_rate(:,1),C3_Gas_exchange_rate(:,4),'Marker','o','LineStyle','none','MarkerFaceColor',[0 0 0],'MarkerEdgeColor',[0 0 0],...
    'LineWidth',1,...
    'Color',[1 0.694117647058824 0.392156862745098],...
    'DisplayName','Dark respiration rate');hold on;
plot(C3_Gas_exchange_rate(:,1),C3_Gas_exchange_rate(:,5),'Marker','^','LineWidth',2,'Color',[1 0 0],...
    'DisplayName','Net Photosynthetic rate',...
    'LineStyle','-');
% xlabel('time (s)');ylabel('\mumol m^{-2} s^{-1}');
% Create xlabel
xlabel('time (s)','FontSize',14,'FontName','Times New Roman');

% Create ylabel
ylabel('\mumol m^{-2} s^{-1}','FontSize',14,'FontName','Times New Roman');
legend('Total Photosynthetic rate','Photorespiration rate','Dark respiration rate','Net Photosynthetic rate');
title('Gas exchanging rates in C_3 leaf at high CO_2','FontSize',18,'FontName','Times New Roman');

%% data storage
global constant_flux;

% save('C3_Gas_exchange_rate.mat','-mat','C3_Gas_exchange_rate');
% save('C3_Vel.mat','-mat','C3_Vel');
% save('constant_flux.mat','-mat','constant_flux');
% save('Result.mat','-mat','Result');


CO2 = CO2_concentration;
Genotype = Enzyme_name;
Substrate = d(size(d,1),:);
%Flux = C3_Vel(size(C3_Vel,1),2:size(C3_Vel,2));
Constant_flux = constant_flux(size(constant_flux,1),2:size(constant_flux,2));
Gas_rate = C3_Gas_exchange_rate(size(C3_Gas_exchange_rate,1),2:size(C3_Gas_exchange_rate,2));
%field_name(CO2,Light,Genotype,Substrate,Flux,Constant_flux,Gas_rate);
profile viewer;
end
