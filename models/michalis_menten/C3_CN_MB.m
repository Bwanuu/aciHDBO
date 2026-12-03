function Enzyme = C3_CN_MB( t,Sub ,pathway,Vmax,K,K_coef_list )


global OLD_TIME;
global TIME_N;

RUBP_chl	  =  	Sub(1)	;
PGA_chl	  =  	Sub(2)	;
DPGA_chl	  =  	Sub(3)	;
GAP_chl              	  =  	Sub(4)	;
DHAP_chl    	  =  	Sub(5)	;
FBP_chl	  =  	Sub(6)	;
E4P_chl	  =  	Sub(7)	;
S7P_chl	  =  	Sub(8)	;
SBP_chl	  =  	Sub(9)	;
F6P_chl	  =  	Sub(10)	;
G6P_chl	  =  	Sub(11)	;
G1P_chl	  =  	Sub(12)	;
Xu5P_chl	  =  	Sub(13)	;
Ru5P_chl	  =  	Sub(14)	;
Ri5P_chl	  =  	Sub(15)	;
ADPG_chl	  =  	Sub(16)	;
Starch_chl	  =  	Sub(17)	;
Maltose_chl	  =  	Sub(18)	;
GLUCOSE_chl	  =  	Sub(19)	;
ATP_chl	  =  	Sub(20)	;
NADPH_chl	  =  	Sub(21)	;
CO2_chl	  =  	Sub(22)	;
O2_chl	  =  	Sub(23)	;
GCEA_chl	  =  	Sub(24)	;
GCA_chl 	  =  	Sub(25)	;
PGCA_chl 	  =  	Sub(26)	;
GCA_cyt	  =  	Sub(27)	;
GOA_cyt	  =  	Sub(28)	;
SER_cyt	  =  	Sub(29)	;
GLY_cyt	  =  	Sub(30)	;
HPR_cyt	  =  	Sub(31)	;
GCEA_cyt	  =  	Sub(32)	;
P2GA_chl	  =  	Sub(33)	;
PEP_chl	  =  	Sub(34)	;
OAA_chl	  =  	Sub(35)	;
MAL_chl	  =  	Sub(36)	;
HCO3_chl	  =  	Sub(37)	;
SUC_cyt	  =  	Sub(38)	;
SUCP_cyt	  =  	Sub(39)	;
UDPG_cyt	  =  	Sub(40)	;
UTP_cyt	  =  	Sub(41)	;
Maltose_cyt	  =  	Sub(42)	;
H6P_cyt	  =  	Sub(43)	;
FBP_cyt	  =  	Sub(44)	;
F26BP_cyt	  =  	Sub(45)	;
GAP_cyt	  =  	Sub(46)	;
DHAP_cyt	  =  	Sub(47)	;
DPGA_cyt	  =  	Sub(48)	;
PGA_cyt	  =  	Sub(49)	;
P2GA_cyt	  =  	Sub(50)	;
PEP_cyt	  =  	Sub(51)	;
OAA_cyt	  =  	Sub(52)	;
MAL_cyt	  =  	Sub(53)	;
PYR_cyt	  =  	Sub(54)	;
FRU_cyt	  =  	Sub(55)	;
GLUCOSE_cyt	  =  	Sub(56)	;
NAD_cyt	  =  	Sub(57)	;
NADP_cyt	  =  	Sub(58)	;
ADP_cyt	  =  	Sub(59)	;
NO3_cyt	  =  	Sub(60)	;
PPi_cyt	  =  	Sub(61)	;
I	  =  	Sub(62)	;
Test5	  =  	Sub(63)	;
Test1	  =  	Sub(64)	;
Test2	  =  	Sub(65)	;
Test3	  =  	Sub(66)	;
PYR_mit	  =  	Sub(67)	;
AcCoA_mit	  =  	Sub(68)	;
OAA_mit	  =  	Sub(69)	;
CIT_mit	  =  	Sub(70)	;
ICIT_mit	  =  	Sub(71)	;
OG_mit	  =  	Sub(72)	;
SuccCoA_mit	  =  	Sub(73)	;
SUCC_mit	  =  	Sub(74)	;
FADH_mit	  =  	Sub(75)	;
FUM_mit	  =  	Sub(76)	;
MAL_mit	  =  	Sub(77)	;
Pi_mit	  =  	Sub(78)	;
ATP_mit	  =  	Sub(79)	;
NADPH_mit	  =  	Sub(80)	;
NADH_mit	  =  	Sub(81)	;
CO2_mit	  =  	Sub(82)	;
OG_cyt	  =  	Sub(83)	;
CIT_cyt	  =  	Sub(84)	;
ICIT_cyt	  =  	Sub(85)	;
GLY_mit	  =  	Sub(86)	;
SER_mit	  =  	Sub(87)	;
NH4_mit	  =  	Sub(88)	;
GLU_cyt	  =  	Sub(89)	;
GLU_chl	  =  	Sub(90)	;
ASP_chl	  =  	Sub(91)	;
ASP_cyt	  =  	Sub(92)	;

NO2_chl	  =  	Sub(93)	;
NH4_chl	  =  	Sub(94)	;
GLN_chl	  =  	Sub(95)	;
FDH_chl	  =  	Sub(96)	;
OG_chl	  =  	Sub(97)	;
ALA_cyt	  =  	Sub(98)	;
Test6	  =  	Sub(99)	;
NO2_cyt	  =  	Sub(100)	;
NH4_cyt	  =  	Sub(101)	;

H2O2_per	  =  	Sub(102)	;
CO2_cyt	  =  	Sub(103)	;
FOA_per	  =  	Sub(104)	;
FOA_mit	  =  	Sub(105)	;
mtlTHF_mit	  =  	Sub(106)	;
forTHF_mit	  =  	Sub(107)	;
mtnTHF_mit	  =  	Sub(108)	;
NO3_out	  =  	Sub(109)	;
NH4_out	  =  	Sub(110)	;
Jmax	  =  	Sub(111)	;




%% test the CO2 pertubation 2019-02-28 Honglong
% if t>= 20000
%     CO2_chl = 800/400*0.012;    
% end

% if t>= 40000
%     CO2_chl = 400/400*0.012;
% end

%% constants in model

% ETC
abs = 0.85; % the absorptance of leaves
f = 0.15; % the spectral quality of the light
I2 = I* abs*(1-f)/2; % the useful light absorbed by PSII
theta = 0.7; % the an empirical curvature factor
J = (I2 + Jmax- sqrt((I2 + Jmax)^2 - 4*theta*I2*Jmax))/(2*theta);


% H+ and HCO3-
H_chl=10^(-8.2) ;
HCO3_cyt = 0.6;


% pools in chloroplast

ADP_pool_chl = 1.5;
P_pool_chl = 25;
NADP_pool_chl = 1;
FD_total_chl = 0.1;

KE25 = 1.2 * 107;
NADP_chl = NADP_pool_chl - NADPH_chl;
ADP_chl = ADP_pool_chl - ATP_chl ;
Pit_chl = P_pool_chl - PGA_chl - 2*DPGA_chl - GAP_chl - DHAP_chl - 2*FBP_chl - F6P_chl - E4P_chl-...
    2*SBP_chl - S7P_chl - Xu5P_chl - Ri5P_chl - Ru5P_chl - 2*RUBP_chl - G6P_chl - G1P_chl - ATP_chl - PGCA_chl - P2GA_chl - PEP_chl;
Pi_chl = 0.5 * (-KE25 + (KE25 * KE25 + 4 * Pit_chl * KE25)^0.5);
PPi_chl = Pit_chl - Pi_chl;
FD_chl = FD_total_chl - FDH_chl; 


%  pools in cytosol 
NADP_pool_cyt = 0.3 ;
NAD_pool_cyt = 1.74 ;
P_pool_cyt = 25 ;
U_pool_cyt =  3.2;
A_pool_cyt = 1;


KE_T3P = 0.05;
KE_H6P1 = 2.3;
KE_H6P2 = 0.28;

G6P_cyt = H6P_cyt / (1/KE_H6P1 + KE_H6P2 + 1);
F6P_cyt = H6P_cyt  * KE_H6P2/(1/KE_H6P1 + KE_H6P2 + 1);
G1P_cyt = H6P_cyt - G6P_cyt - F6P_cyt;

NADH_cyt = NAD_pool_cyt - NAD_cyt;
NADPH_cyt = NADP_pool_cyt - NADP_cyt;
ATP_cyt = A_pool_cyt - ADP_cyt;
UDP_cyt = U_pool_cyt - UTP_cyt - UDPG_cyt;
Pi_cyt = P_pool_cyt - (GAP_cyt + DHAP_cyt) - H6P_cyt - SUCP_cyt - PGA_cyt - P2GA_cyt - PEP_cyt - ATP_cyt - UTP_cyt ...
    - 2*(FBP_cyt + F26BP_cyt + DPGA_cyt + PPi_cyt); % total concentration of inorganic P in cytsol

%  pools in mitochondria
NADP_pool_mit = 0.3;
NAD_pool_mit = 2.0;
ADP_pool_mit = 3;
FAD_pool_mit = 0.5;
CoA_pool_mit = 0.3;
THF_pool_mit = 0.5; 

NADP_mit = NADP_pool_mit - NADPH_mit;
NAD_mit = NAD_pool_mit - NADH_mit;
ADP_mit = ADP_pool_mit - ATP_mit;
FAD_mit = FAD_pool_mit - FADH_mit;
CoASH_mit = CoA_pool_mit - AcCoA_mit - SuccCoA_mit;
THF_mit = THF_pool_mit - mtlTHF_mit - mtnTHF_mit;

%%
% global Vmax     ;
V1	 = 	Vmax(1)	;
V2	 = 	Vmax(2)	;
V3	 = 	Vmax(3)	;
V4	 = 	Vmax(4)	;
V5	 = 	Vmax(5)	;
V6	 = 	Vmax(6)	;
V7	 = 	Vmax(7)	;
V8	 = 	Vmax(8)	;
V9	 = 	Vmax(9)	;
V10	 = 	Vmax(10)	;
V11_temp	 = 	Vmax(11)	;
V12	 = 	Vmax(12)	;
V13	 = 	Vmax(13)	;
V14	 = 	Vmax(14)	;
V15	 = 	Vmax(15)	;
V16	 = 	Vmax(16)	;
V17	 = 	Vmax(17)	;
V18	 = 	Vmax(18)	;
V19	 = 	Vmax(19)	;
V20	 = 	Vmax(20)	;
V_starch1	 = 	Vmax(21)	;
V_starch2	 = 	Vmax(22)	;
V23	 = 	Vmax(23)	;
V24	 = 	Vmax(24)	;
V25max	 = 	Vmax(25)	;
V26	 = 	Vmax(26)	;
V27	 = 	Vmax(27)	;
V28	 = 	Vmax(28)	;
V29	 = 	Vmax(29)	;
V30	 = 	Vmax(30)	;
V31	 = 	Vmax(31)	;
V32	 = 	Vmax(32)	;
V33	 = 	Vmax(33)	;
			
V112	 = 	Vmax(34)	;
V113	 = 	Vmax(35)	;
V121	 = 	Vmax(36)	;
V122	 = 	Vmax(37)	;
V123	 = 	Vmax(38)	;
V124	 = 	Vmax(39)	;
V131	 = 	Vmax(40)	;
V2T	 = 	Vmax(41)	;
V1T	 = 	Vmax(42)	;
V_GlyT_mit	 = 	Vmax(43)	;
V_SerT_mit	 = 	Vmax(44)	;
Vm_Gly_cyt_sink	 = 	Vmax(45)	;
Vm_Ser_cyt_sink	 = 	Vmax(46)	;
			
Vm_gchl1	 = 	Vmax(47)	;
Vm_gchl2	 = 	Vmax(48)	;
Vm_gchl3	 = 	Vmax(49)	;
Vm_gchl5	 = 	Vmax(50)	;
Vm_gchl7	 = 	Vmax(51)	;
Vm_gchl8	 = 	Vmax(52)	;
Vm_gchl4	 = 	Vmax(53)	;
Vm_MOT	 = 	Vmax(54)	;
			
Vmg3_cyt	 = 	Vmax(55)	;
Vm51_cyt	 = 	Vmax(56)	;
Vm52_cyt	 = 	Vmax(57)	;
Vm55_cyt	 = 	Vmax(58)	;
Vm56_cyt	 = 	Vmax(59)	;
Vm57_cyt	 = 	Vmax(60)	;
Vm58_cyt	 = 	Vmax(61)	;
Vm59_cyt	 = 	Vmax(62)	;
Vm60_cyt	 = 	Vmax(63)	;
Vm61_cyt	 = 	Vmax(64)	;
Vm62_cyt	 = 	Vmax(65)	;
Vmg91_cyt	 = 	Vmax(66)	;
Vmg92_cyt	 = 	Vmax(67)	;
			
Vmg10_cyt	 = 	Vmax(68)	;
Vmg111_cyt	 = 	Vmax(69)	;
Vmg112_cyt	 = 	Vmax(70)	;
Vmg13_cyt	 = 	Vmax(71)	;
Vmg14_cyt	 = 	Vmax(72)	;
Vmg15_cyt	 = 	Vmax(73)	;
			
Vmg41_cyt	 = 	Vmax(74)	;
Vmg42_cyt	 = 	Vmax(75)	;
Vmg5_cyt	 = 	Vmax(76)	;
Vmg6_cyt	 = 	Vmax(77)	;
Vmg7_cyt	 = 	Vmax(78)	;
Vmg81_cyt	 = 	Vmax(79)	;
Vmg821_cyt	 = 	Vmax(80)	;
Vmg822_cyt	 = 	Vmax(81)	;
Vm_PPDK_cyt	 = 	Vmax(82)	;
Vmg84_cyt	 = 	Vmax(83)	;
Vm_NADs_cyt	 = 	Vmax(84)	;
Vm_NADPs_cyt	 = 	Vmax(85)	;
VmNa1_cyt	 = 	Vmax(86)	;
Vm_OAA_to_sink_cyt	 = 	Vmax(87)	;
Vm_MAL_to_sink_cyt	 = 	Vmax(88)	;
Vm_PYR_to_sink_cyt	 = 	Vmax(89)	;
			
Vm_T1	 = 	Vmax(90)	;
Vm_T2	 = 	Vmax(91)	;
Vm_T3	 = 	Vmax(92)	;
Vm_T4_NAD	 = 	Vmax(93)	;
Vm_T4_NADP	 = 	Vmax(94)	;
Vm_T5	 = 	Vmax(95)	;
Vm_T6	 = 	Vmax(96)	;
Vm_T7	 = 	Vmax(97)	;
Vm_T8	 = 	Vmax(98)	;
Vm_T9	 = 	Vmax(99)	;
Vm_T10	 = 	Vmax(100)	;
Vm_T11	 = 	Vmax(101)	;
Vm_T12	 = 	Vmax(102)	;
Vm_E1	 = 	Vmax(103)	;
Vm_E2	 = 	Vmax(104)	;
Vm_E3	 = 	Vmax(105)	;
Vm_CIT_sink_cyt	 = 	Vmax(106)	;
Vm_OG_sink_cyt	 = 	Vmax(107)	;
Vm_TCAT_PYR	 = 	Vmax(108)	;
Vm_TCAT_MAL	 = 	Vmax(109)	;
Vm_TCAT_OAA	 = 	Vmax(110)	;
Vm_TCAT_ATP	 = 	Vmax(111)	;
Vm_TCAT_CIT	 = 	Vmax(112)	;
Vm_TCAT_OG	 = 	Vmax(113)	;
			
Vm_NR_cyt	 = 	Vmax(114)	;
V_NiR_chl	 = 	Vmax(115)	;
V_GS_chl	 = 	Vmax(116)	;
V_GOGAT_chl	 = 	Vmax(117)	;
V_DiT1_chl	 = 	Vmax(118)	;
V_DiT2_chl	 = 	Vmax(119)	;
V_NO2T_chl	 = 	Vmax(120)	;
V_NH4T_mit	 = 	Vmax(121)	;
V_NH4T_chl	 = 	Vmax(122)	;
V_NO3T_cell	 = 	Vmax(123)	;
V_NH4T_cell	 = 	Vmax(124)	;
V_NH4T_sink_cyt	 = 	Vmax(125)	;
VmGPT_cyt	 = 	Vmax(126)	;
VmGOT_cyt	 = 	Vmax(127)	;
VmGLU_sink	 = 	Vmax(128)	;
VmALA_sink	 = 	Vmax(129)	;
VmASP_sink	 = 	Vmax(130)	;
VmGLN_sink	 = 	Vmax(131)	;
VmNO2_sink	 = 	Vmax(132)	;
V132	=	Vmax(133)	;
VT_FOA	=	Vmax(134)	;
Vf2_FS	=	Vmax(135)	;
Vf3_CYC	=	Vmax(136)	;
Vf4_DHY	=	Vmax(137)	;

ATP_yield	=	Vmax(138)	;
NADPH_yield	=	Vmax(139)	;
V_NO3T_sink_cyt	=	Vmax(140)	;





%%
% global K    ;
KM11	 = 	K(1,1)		*K_coef_list(1)	;
KM12	 = 	K(1,2)		*K_coef_list(2)	;
KM13	 = 	K(1,3)		*K_coef_list(3)	;
KI11	 = 	K(1,4)		*K_coef_list(4)	;
KI12	 = 	K(1,5)		*K_coef_list(5)	;
KI13	 = 	K(1,6)		*K_coef_list(6)	;
KI14	 = 	K(1,7)		*K_coef_list(7)	;
KI15	 = 	K(1,8)		*K_coef_list(8)	;
KM2_ATP	 = 	K(2,1)		*K_coef_list(9)	;
KM2_ADP	 = 	K(2,2)		*K_coef_list(10)	;
KM2_PGA	 = 	K(2,3)		*K_coef_list(11)	;
KM2_DPGA	 = 	K(2,4)		*K_coef_list(12)	;
KI2_ADP	 = 	K(2,5)		*K_coef_list(13)	;
KE2	 = 	K(2,6)		*K_coef_list(14)	;
KM31a	 = 	K(3,1)		*K_coef_list(15)	;
KM32b	 = 	K(3,2)		*K_coef_list(16)	;
KM4_GAP_temp	 = 	K(4,1)		*K_coef_list(17)	;
KM4_DHAP	 = 	K(4,2)		*K_coef_list(18)	;
KE4	 = 	K(4,3)		*K_coef_list(19)	;
KI4_RUBP	 = 	K(4,4)		*K_coef_list(20)	;
KI4_Pi	 = 	K(4,5)		*K_coef_list(21)	;
KI4_FBP	 = 	K(4,6)		*K_coef_list(22)	;
KI4_PGA	 = 	K(4,7)		*K_coef_list(23)	;
KI4_PGCA	 = 	K(4,8)		*K_coef_list(24)	;
KM51	 = 	K(5,1)		*K_coef_list(25)	;
KM52	 = 	K(5,2)		*K_coef_list(26)	;
KM53	 = 	K(5,3)		*K_coef_list(27)	;
KE5	 = 	K(5,4)		*K_coef_list(28)	;
KM61	 = 	K(6,1)		*K_coef_list(29)	;
KI61	 = 	K(6,2)		*K_coef_list(30)	;
KI62	 = 	K(6,3)		*K_coef_list(31)	;
KE6	 = 	K(6,4)		*K_coef_list(32)	;
KE57	 = 	K(7,1)		*K_coef_list(33)	;
Km8p5p	 = 	K(7,2)		*K_coef_list(34)	;
Km5p5p	 = 	K(7,3)		*K_coef_list(35)	;
KE810	 = 	K(7,4)		*K_coef_list(36)	;
Km5gap	 = 	K(7,5)		*K_coef_list(37)	;
Km8f6p	 = 	K(7,6)		*K_coef_list(38)	;
Km8s7p	 = 	K(7,7)		*K_coef_list(39)	;
Km8gap	 = 	K(7,8)		*K_coef_list(40)	;
KM8	 = 	K(8,1)		*K_coef_list(41)	;
KM81	 = 	K(8,2)		*K_coef_list(42)	;
KM82	 = 	K(8,3)		*K_coef_list(43)	;
KE8	 = 	K(8,4)		*K_coef_list(44)	;
KM9	 = 	K(9,1)		*K_coef_list(45)	;
KI9	 = 	K(9,2)		*K_coef_list(46)	;
KE9	 = 	K(9,3)		*K_coef_list(47)	;
KI9_S7P	 = 	K(9,4)		*K_coef_list(48)	;
KI9_GCEA	 = 	K(9,5)		*K_coef_list(49)	;
KI9_PGCA	 = 	K(9,6)		*K_coef_list(50)	;
KM10	 = 	K(10,1)		*K_coef_list(51)	;
KM101	 = 	K(10,2)		*K_coef_list(52)	;
KM102	 = 	K(10,3)		*K_coef_list(53)	;
KM103	 = 	K(10,4)		*K_coef_list(54)	;
KE10	 = 	K(10,5)		*K_coef_list(55)	;
KM11_Ri5P	 = 	K(11,1)		*K_coef_list(56)	;
KM11_Ru5P	 = 	K(11,2)		*K_coef_list(57)	;
KE11	 = 	K(11,3)		*K_coef_list(58)	;
KA11_RUBP	 = 	K(11,4)		*K_coef_list(59)	;
KM12_Xu5P	 =	K(12,1)		*K_coef_list(60)	;
KM12_Ru5P	 =	K(12,2)		*K_coef_list(61)	;
KE12	 =	K(12,3)		*K_coef_list(62)	;
KM131	 =	K(13,1)		*K_coef_list(63)	;
KM132	 =	K(13,2)		*K_coef_list(64)	;
KI131	 =	K(13,3)		*K_coef_list(65)	;
KI132	 =	K(13,4)		*K_coef_list(66)	;
KI133	 =	K(13,5)		*K_coef_list(67)	;
KI134	 =	K(13,6)		*K_coef_list(68)	;
KI135	 =	K(13,7)		*K_coef_list(69)	;
KE13	 =	K(13,8)		*K_coef_list(70)	;
KM161	 =	K(16,1)		*K_coef_list(71)	;
KM162	 =	K(16,2)		*K_coef_list(72)	;
KM163	 =	K(16,3)		*K_coef_list(73)	;
KE16	 =	K(16,4)		*K_coef_list(74)	;
KM17_FD	 =	K(17,1)		*K_coef_list(75)	;
KM17_FDH	 =	K(17,2)		*K_coef_list(76)	;
KE17	 =	K(17,3)		*K_coef_list(77)	;
KM_starch1_F6P	 =	K(21,1)		*K_coef_list(78)	;
KM_starch1_G6P	 =	K(21,2)		*K_coef_list(79)	;
KE_starch1	 =	K(21,3)		*K_coef_list(80)	;
KM_starch2_G6P	 =	K(22,1)		*K_coef_list(81)	;
KM_starch2_G1P	 =	K(22,2)		*K_coef_list(82)	;
KE_starch2	 =	K(22,3)		*K_coef_list(83)	;
KM231	 =	K(23,1)		*K_coef_list(84)	;
KM232	 =	K(23,2)		*K_coef_list(85)	;
KM233	 =	K(23,3)		*K_coef_list(86)	;
KM234	 =	K(23,4)		*K_coef_list(87)	;
KE23	 =	K(23,5)		*K_coef_list(88)	;
KI23_Pi	 =	K(23,6)		*K_coef_list(89)	;
KA23_PGA	 =	K(23,7)		*K_coef_list(90)	;
KM241	 =	K(24,1)		*K_coef_list(91)	;
KM242	 =	K(24,2)		*K_coef_list(92)	;
KE24	 =	K(24,3)		*K_coef_list(93)	;
KE25	 =	K(25,1)		*K_coef_list(94)	;
KM25_Pi	 =	K(25,2)		*K_coef_list(95)	;
MaxCoeff	 =	K(25,3)		*K_coef_list(96)	;
KM313	 =	K(31,1)		*K_coef_list(97)	;
KE31_DHAP	 =	K(31,2)		*K_coef_list(98)	;
KM32	 =	K(32,1)		*K_coef_list(99)	;
KE32_PGA	 =	K(32,2)		*K_coef_list(100)	;
KM33	 =	K(33,1)		*K_coef_list(101)	;
KE33_GAP	 =	K(33,2)		*K_coef_list(102)	;
KM112	 =	K(34,1)		*K_coef_list(103)	;
KI1122	 =	K(34,2)		*K_coef_list(104)	;
KI1121	 =	K(34,3)		*K_coef_list(105)	;
KM1131	 =	K(35,1)		*K_coef_list(106)	;
KM1132	 =	K(35,2)		*K_coef_list(107)	;
KI113	 =	K(35,3)		*K_coef_list(108)	;
KE113	 =	K(35,4)		*K_coef_list(109)	;
KM121	 =	K(36,1)		*K_coef_list(110)	;
KM1221	 =	K(37,1)		*K_coef_list(111)	;
KM1222	 =	K(37,2)		*K_coef_list(112)	;
KI1221	 =	K(37,3)		*K_coef_list(113)	;
KE122	 =	K(37,4)		*K_coef_list(114)	;
KM1232	 =	K(38,1)		*K_coef_list(115)	;
KM123	 =	K(38,2)		*K_coef_list(116)	;
KI123	 =	K(38,3)		*K_coef_list(117)	;
KE123	 =	K(38,4)		*K_coef_list(118)	;
KM1241	 =	K(39,1)		*K_coef_list(119)	;
KM1242	 =	K(39,2)		*K_coef_list(120)	;
KI124	 =	K(39,3)		*K_coef_list(121)	;
KE124	 =	K(39,4)		*K_coef_list(122)	;
KM1311	 =	K(40,1)		*K_coef_list(123)	;
KM1312	 =	K(40,2)		*K_coef_list(124)	;
KI1311	 =	K(40,3)		*K_coef_list(125)	;
KI1312	 =	K(40,4)		*K_coef_list(126)	;
KM131_THF	 =	K(40,5)		*K_coef_list(127)	;
KM1012	 =	K(41,1)		*K_coef_list(128)	;
KI1012	 =	K(41,2)		*K_coef_list(129)	;
KM1011	 =	K(42,1)		*K_coef_list(130)	;
KI1011	 =	K(42,2)		*K_coef_list(131)	;
KM_GlyT_mit	 =	K(43,1)		*K_coef_list(132)	;
KM_SerT_mit	 =	K(44,1)		*K_coef_list(133)	;
Km_Gly_cyt_sink	 = 	K(45,1)		*K_coef_list(134)	;
Km_Ser_cyt_sink	 = 	K(46,1)		*K_coef_list(135)	;






KM_gchl11	 = 	K(47,1)		*K_coef_list(136)	;
KM_gchl12	 = 	K(47,2)		*K_coef_list(137)	;
KE_gchl1	 = 	K(47,3)		*K_coef_list(138)	;
KM_gchl21	 = 	K(48,1)		*K_coef_list(139)	;
KM_gchl22	 = 	K(48,2)		*K_coef_list(140)	;
KE_gchl2	 = 	K(48,3)		*K_coef_list(141)	;
KM_gchl31	 = 	K(49,1)		*K_coef_list(142)	;
KM_gchl32	 = 	K(49,2)		*K_coef_list(143)	;
KI_PEPC_MAL_chl	 = 	K(49,3)		*K_coef_list(144)	;
KI_PEPC_GLU_chl	 = 	K(49,4)		*K_coef_list(145)	;
KI_PEPC_ASP_chl	 = 	K(49,5)		*K_coef_list(146)	;
KA_PEPC_G6P_chl	 = 	K(49,6)		*K_coef_list(147)	;
KM_gchl51	 = 	K(50,1)		*K_coef_list(148)	;
KM_gchl52	 = 	K(50,2)		*K_coef_list(149)	;
KM_gchl7	 = 	K(51,1)		*K_coef_list(150)	;
KM_gchl8	 = 	K(52,1)		*K_coef_list(151)	;
KM_gchl41	 = 	K(53,1)		*K_coef_list(152)	;
KM_gchl42	 = 	K(53,2)		*K_coef_list(153)	;
KM_gchl43	 = 	K(53,3)		*K_coef_list(154)	;
KM_gchl44	 = 	K(53,4)		*K_coef_list(155)	;
KE_gchl4	 = 	K(53,5)		*K_coef_list(156)	;
KM_MOT_MAL_chl	 = 	K(54,1)		*K_coef_list(157)	;
KM_MOT_OAA_cyt	 = 	K(54,2)		*K_coef_list(158)	;
KE_OMT_chl	 = 	K(54,3)		*K_coef_list(159)	;
KE_g3_cyt	 = 	K(55,1)		*K_coef_list(160)	;
KMg3_DHAP_cyt	 = 	K(55,2)		*K_coef_list(161)	;
KMg3_GAP_cyt	 = 	K(55,3)		*K_coef_list(162)	;
KIg3_P2GA_cyt	 = 	K(55,4)		*K_coef_list(163)	;
KE_51_cyt	 = 	K(56,1)		*K_coef_list(164)	;
KM51_DHAP_cyt	 = 	K(56,2)		*K_coef_list(165)	;
KM51_GAP_cyt	 = 	K(56,3)		*K_coef_list(166)	;
KM51_FBP_cyt	 = 	K(56,4)		*K_coef_list(167)	;
KE_52_cyt	 = 	K(57,1)		*K_coef_list(168)	;
KM52_FBP_cyt	 = 	K(57,2)		*K_coef_list(169)	;
KM52_F6P_cyt	 = 	K(57,3)		*K_coef_list(170)	;
KM52_Pi_cyt	 = 	K(57,4)		*K_coef_list(171)	;
KI52_F26BP_cyt	 = 	K(57,5)		*K_coef_list(172)	;
KI52_AMP_cyt	 = 	K(57,6)		*K_coef_list(173)	;
KE_55_cyt	 = 	K(58,1)		*K_coef_list(174)	;
KM55_G1P_cyt	 = 	K(58,2)		*K_coef_list(175)	;
KM55_UTP_cyt	 = 	K(58,3)		*K_coef_list(176)	;
KM55_PPi_cyt	 = 	K(58,4)		*K_coef_list(177)	;
KM55_UDPG_cyt	 = 	K(58,5)		*K_coef_list(178)	;
KE_56_cyt	 = 	K(59,1)		*K_coef_list(179)	;
KM56_UDPG_cyt	 = 	K(59,2)		*K_coef_list(180)	;
KM56_F6P_cyt	 = 	K(59,3)		*K_coef_list(181)	;
KM56_SUCP_cyt	 = 	K(59,4)		*K_coef_list(182)	;
KM56_UDP_cyt	 = 	K(59,5)		*K_coef_list(183)	;
KE_57_cyt	 = 	K(60,1)		*K_coef_list(184)	;
KM57_SUCP_cyt	 = 	K(60,2)		*K_coef_list(185)	;
KM57_Pi_cyt	 = 	K(60,3)		*K_coef_list(186)	;
KM57_SUC_cyt	 = 	K(60,4)		*K_coef_list(187)	;
KM58_F26BP_cyt	 = 	K(61,1)		*K_coef_list(188)	;
KI58_Pi_cyt	 = 	K(61,2)		*K_coef_list(189)	;
KI58_F6P_cyt	 = 	K(61,3)		*K_coef_list(190)	;
KI58_FBP_cyt	 = 	K(61,4)		*K_coef_list(191)	;
KM59_F6P_cyt	 = 	K(62,1)		*K_coef_list(192)	;
KM59_ATP_cyt	 = 	K(62,2)		*K_coef_list(193)	;
KM59_F26BP_cyt	 = 	K(62,3)		*K_coef_list(194)	;
KM59_ADP_cyt	 = 	K(62,4)		*K_coef_list(195)	;
KI59_PPi_cyt	 = 	K(62,5)		*K_coef_list(196)	;
KI59_PEP_cyt	 = 	K(62,6)		*K_coef_list(197)	;
KI59_DHAP_cyt	 = 	K(62,7)		*K_coef_list(198)	;
KI59_PGA_cyt	 = 	K(62,8)		*K_coef_list(199)	;
KA59_Pi_cyt	 = 	K(62,9)		*K_coef_list(200)	;
KE_59_cyt	 = 	K(62,10)		*K_coef_list(201)	;
KE_60_cyt	 = 	K(63,1)		*K_coef_list(202)	;
KM60_ATP_cyt	 = 	K(63,2)		*K_coef_list(203)	;
KM60_UDP_cyt	 = 	K(63,3)		*K_coef_list(204)	;
KM60_UTP_cyt	 = 	K(63,4)		*K_coef_list(205)	;
KM60_ADP_cyt	 = 	K(63,5)		*K_coef_list(206)	;
KM61_PPi_cyt	 = 	K(64,1)		*K_coef_list(207)	;
KE_62_cyt	 = 	K(65,1)		*K_coef_list(208)	;
KM62_SUC_cyt	 = 	K(65,2)		*K_coef_list(209)	;
KE_g91_cyt	 = 	K(66,1)		*K_coef_list(210)	;
KMg91_F6P_cyt	 = 	K(66,2)		*K_coef_list(211)	;
KMg91_PPi_cyt	 = 	K(66,3)		*K_coef_list(212)	;
KMg91_FBP_cyt	 = 	K(66,4)		*K_coef_list(213)	;
KMg91_Pi_cyt	 = 	K(66,5)		*K_coef_list(214)	;
KIg91_Pi_cyt	 = 	K(66,6)		*K_coef_list(215)	;
KIg91_PEP_cyt	 = 	K(66,7)		*K_coef_list(216)	;
KAg91_F26BP_cyt	 = 	K(66,8)		*K_coef_list(217)	;
KE_g92_cyt	 = 	K(67,1)		*K_coef_list(218)	;
KMg92_F6P_cyt	 = 	K(67,2)		*K_coef_list(219)	;
KMg92_ATP_cyt	 = 	K(67,3)		*K_coef_list(220)	;
KIg92_P2GA_cyt	 = 	K(67,4)		*K_coef_list(221)	;
KIg92_PPi_cyt	 = 	K(67,5)		*K_coef_list(222)	;
KIg92_PEP_cyt	 = 	K(67,6)		*K_coef_list(223)	;
KAg92_Pi_cyt	 = 	K(67,7)		*K_coef_list(224)	;
KMg10_SUC_cyt	 = 	K(68,1)		*K_coef_list(225)	;
KMg111_FRU_cyt	 = 	K(69,1)		*K_coef_list(226)	;
KMg111_ATP_cyt	 = 	K(69,2)		*K_coef_list(227)	;
KMg112_GLUCOSE_cyt	 = 	K(70,1)		*K_coef_list(228)	;
KMg112_ATP_cyt	 = 	K(70,2)		*K_coef_list(229)	;
KE_g13_cyt	 = 	K(71,1)		*K_coef_list(230)	;
KMg13_SUC_cyt	 = 	K(71,2)		*K_coef_list(231)	;
KMg13_UDP_cyt	 = 	K(71,3)		*K_coef_list(232)	;
KMg13_FRU_cyt	 = 	K(71,4)		*K_coef_list(233)	;
KMg13_UDPG_cyt	 = 	K(71,5)		*K_coef_list(234)	;
KE_g14_Trans	 = 	K(72,1)		*K_coef_list(235)	;
KMg14_G6P_chl	 = 	K(72,2)		*K_coef_list(236)	;
KMg14_Pi_cyt	 = 	K(72,3)		*K_coef_list(237)	;
KMg14_G6P_cyt	 = 	K(72,4)		*K_coef_list(238)	;
KMg14_Pi_chl	 = 	K(72,5)		*K_coef_list(239)	;
KE_g15_Trans	 = 	K(73,1)		*K_coef_list(240)	;
KMg15_G1P_chl	 = 	K(73,2)		*K_coef_list(241)	;
KMg15_Pi_cyt	 = 	K(73,3)		*K_coef_list(242)	;
KMg15_G1P_cyt	 = 	K(73,4)		*K_coef_list(243)	;
KMg15_Pi_chl	 = 	K(73,5)		*K_coef_list(244)	;
KE_g41_cyt	 = 	K(76,1)		*K_coef_list(245)	;
KMg41_GAP_cyt	 = 	K(76,2)		*K_coef_list(246)	;
KMg41_NAD_cyt	 = 	K(76,3)		*K_coef_list(247)	;
KMg41_Pi_cyt	 = 	K(76,4)		*K_coef_list(248)	;
KMg41_DPGA_cyt	 = 	K(76,5)		*K_coef_list(249)	;
KMg41_NADH_cyt	 = 	K(76,6)		*K_coef_list(250)	;
KE_g42_cyt	 = 	K(77,1)		*K_coef_list(251)	;
KMg42_DPGA_cyt	 = 	K(77,2)		*K_coef_list(252)	;
KMg42_ADP_cyt	 = 	K(77,3)		*K_coef_list(253)	;
KMg42_PGA_cyt	 = 	K(77,4)		*K_coef_list(254)	;
KMg42_ATP_cyt	 = 	K(77,5)		*K_coef_list(255)	;
KE_g5_cyt	 = 	K(78,1)		*K_coef_list(256)	;
KMg5_GAP_cyt	 = 	K(78,2)		*K_coef_list(257)	;
KMg5_NADP_cyt	 = 	K(78,3)		*K_coef_list(258)	;
KE_g6_cyt	 = 	K(79,1)		*K_coef_list(259)	;
KMg6_PGA_cyt	 = 	K(79,2)		*K_coef_list(260)	;
KMg6_P2GA_cyt	 = 	K(79,3)		*K_coef_list(261)	;
KE_g7_cyt	 = 	K(80,1)		*K_coef_list(262)	;
KMg7_P2GA_cyt	 = 	K(80,2)		*K_coef_list(263)	;
KMg7_PEP_cyt	 = 	K(80,3)		*K_coef_list(264)	;
KMg81_PEP_cyt	 = 	K(81,1)		*K_coef_list(265)	;
KMg81_ADP_cyt	 = 	K(81,2)		*K_coef_list(266)	;
KIg81_GLU_cyt	 = 	K(81,3)		*K_coef_list(267)	;
KIg81_OAA_cyt	 = 	K(81,4)		*K_coef_list(268)	;
KAg81_ASP_cyt	 = 	K(81,5)		*K_coef_list(269)	;
KMg821_PEP_cyt	 = 	K(82,1)		*K_coef_list(270)	;
KMg821_HCO3_cyt	 = 	K(82,2)		*K_coef_list(271)	;
KIg821_MAL_cyt	 = 	K(82,3)		*K_coef_list(272)	;
KIg821_GLU_cyt	 = 	K(82,4)		*K_coef_list(273)	;
KIg821_ASP_cyt	 = 	K(82,5)		*K_coef_list(274)	;
KAg821_G6P_cyt	 = 	K(82,6)		*K_coef_list(275)	;
KE_g822_cyt	 = 	K(83,1)		*K_coef_list(276)	;
KMg822_OAA_cyt	 = 	K(83,2)		*K_coef_list(277)	;
KMg822_NADH_cyt	 = 	K(83,3)		*K_coef_list(278)	;
KMg822_MAL_cyt	 = 	K(83,4)		*K_coef_list(279)	;
KMg822_NAD_cyt	 = 	K(83,5)		*K_coef_list(280)	;
KM_PPDK_PYR_cyt	 = 	K(84,1)		*K_coef_list(281)	;
KM_PPDK_ATP_cyt	 = 	K(84,2)		*K_coef_list(282)	;
KI_PPDK_PEP_cyt	 = 	K(84,3)		*K_coef_list(283)	;
KMg84_ATP_cyt	 = 	K(85,1)		*K_coef_list(284)	;
KM_NADs_NADH_cyt	 = 	K(86,1)		*K_coef_list(285)	;




KM_NADs_ADP_cyt	 = 	K(86,2)		*K_coef_list(286)	;
KM_NADs_Pi_cyt	 = 	K(86,3)		*K_coef_list(287)	;
KM_NADPs_NADPH_cyt	 = 	K(87,1)		*K_coef_list(288)	;
KM_NADPs_ADP_cyt	 = 	K(87,2)		*K_coef_list(289)	;
KM_NADPs_Pi_cyt	 = 	K(87,3)		*K_coef_list(290)	;
KMNa1_NO3_cyt	 = 	K(88,1)		*K_coef_list(291)	;
KMNa1_NADH_cyt	 = 	K(88,2)		*K_coef_list(292)	;
KMNa1_OG_cyt	 = 	K(88,3)		*K_coef_list(293)	;
KMg_OAA_to_sink_cyt	 = 	K(89,1)		*K_coef_list(294)	;
KMg_MAL_to_sink_cyt	 = 	K(90,1)		*K_coef_list(295)	;
KMg_PYR_to_sink_cyt	 = 	K(91,1)		*K_coef_list(296)	;
KMT1_PYR_mit	 = 	K(92,1)		*K_coef_list(297)	;
KMT1_NAD_mit	 = 	K(92,2)		*K_coef_list(298)	;
KMT1_CoASH_mit	 = 	K(92,3)		*K_coef_list(299)	;
KiT1_NADH_mit	 = 	K(92,4)		*K_coef_list(300)	;
KiT1_AcCoA_mit	 = 	K(92,5)		*K_coef_list(301)	;
KiT1_Glyoxylate_mit	 = 	K(92,6)		*K_coef_list(302)	;
KiT1_ADP_mit	 = 	K(92,7)		*K_coef_list(303)	;
KiT1_NH4_mit	 = 	K(92,8)		*K_coef_list(304)	;
KiT1_ATP_mit	 = 	K(92,9)		*K_coef_list(305)	;
KaT1_PYR_mit	 = 	K(92,10)		*K_coef_list(306)	;
KMT2_OAA_mit	 = 	K(93,1)		*K_coef_list(307)	;
KMT2_AcCoA_mit	 = 	K(93,2)		*K_coef_list(308)	;
KMT3_CIT_mit	 = 	K(94,1)		*K_coef_list(309)	;
KMT3_ICIT_mit	 = 	K(94,2)		*K_coef_list(310)	;
KET3	 = 	K(94,3)		*K_coef_list(311)	;
KMT4_NAD_NAD_mit	 = 	K(95,1)		*K_coef_list(312)	;
KMT4_NAD_ICIT_mit	 = 	K(95,2)		*K_coef_list(313)	;
KiT4_NAD_NADH_mit	 = 	K(95,3)		*K_coef_list(314)	;
KiT4_NAD_NADPH_mit	 = 	K(95,4)		*K_coef_list(315)	;
KMT4_NADP_NADP_mit	 = 	K(96,1)		*K_coef_list(316)	;
KMT4_NADP_ICIT_mit	 = 	K(96,2)		*K_coef_list(317)	;
KiT4_NADP_NADH_mit	 = 	K(96,3)		*K_coef_list(318)	;
KiT4_NADP_NADPH_mit	 = 	K(96,4)		*K_coef_list(319)	;
KMT5_OG_mit	 = 	K(97,1)		*K_coef_list(320)	;
KMT5_CoASH_mit	 = 	K(97,2)		*K_coef_list(321)	;
KMT6_NAD_mit	 = 	K(97,3)		*K_coef_list(322)	;
KMT6_SuccCoA_mit	 = 	K(98,1)		*K_coef_list(323)	;
KMT6_ADP_mit	 = 	K(98,2)		*K_coef_list(324)	;
KMT6_Pi_mit	 = 	K(98,3)		*K_coef_list(325)	;
KiT6_CIT_mit	 = 	K(98,4)		*K_coef_list(326)	;
KiT6_ICIT_mit	 = 	K(98,5)		*K_coef_list(327)	;
KiT6_CoASH_mit	 = 	K(98,6)		*K_coef_list(328)	;
KiT6_SUCC_mit	 = 	K(98,7)		*K_coef_list(329)	;
KiT6_FUM_mit	 = 	K(98,8)		*K_coef_list(330)	;
KiT6_MAL_mit	 = 	K(98,9)		*K_coef_list(331)	;
KiT6_OAA_mit	 = 	K(98,10)		*K_coef_list(332)	;
KaT6_OG_mit	 = 	K(98,11)		*K_coef_list(333)	;
KET7	 = 	K(99,1)		*K_coef_list(334)	;
KMT7_Succ_mit	 = 	K(99,2)		*K_coef_list(335)	;
KMT7_FAD_mit	 = 	K(99,3)		*K_coef_list(336)	;
KE_T8	 = 	K(100,1)		*K_coef_list(337)	;
KMT8_MAL_mit	 = 	K(100,2)		*K_coef_list(338)	;
KMT8_FUM_mit	 = 	K(100,3)		*K_coef_list(339)	;
KiT8_OG_mit	 = 	K(100,4)		*K_coef_list(340)	;
KiT8_PYR_mit	 = 	K(100,5)		*K_coef_list(341)	;
KiT8_AcCoA_mit	 = 	K(100,6)		*K_coef_list(342)	;
KE_T9	 = 	K(101,1)		*K_coef_list(343)	;
KMT9_MAL_mit	 = 	K(101,2)		*K_coef_list(344)	;
KMT9_NAD_mit	 = 	K(101,3)		*K_coef_list(345)	;
KMT9_OAA_mit	 = 	K(101,4)		*K_coef_list(346)	;
KMT9_NADH_mit	 = 	K(101,5)		*K_coef_list(347)	;
KMT10_MAL_mit	 = 	K(102,1)		*K_coef_list(348)	;
KMT10_NAD_mit	 = 	K(102,2)		*K_coef_list(349)	;
KaT10_CoASH_mit	 = 	K(102,3)		*K_coef_list(350)	;
KaT10_FUM_mit	 = 	K(102,4)		*K_coef_list(351)	;
KE_T11	 = 	K(103,1)		*K_coef_list(352)	;
KMT11_CIT_cyt	 = 	K(103,2)		*K_coef_list(353)	;
KMT11_ICIT_cyt	 = 	K(103,3)		*K_coef_list(354)	;
KMT12_ICIT_cyt	 = 	K(104,1)		*K_coef_list(355)	;
KMT12_NADP_cyt	 = 	K(104,2)		*K_coef_list(356)	;
KME1_NADH_mit	 = 	K(105,1)		*K_coef_list(357)	;
KME1_ADP_mit	 = 	K(105,2)		*K_coef_list(358)	;
KME1_Pi_mit	 = 	K(105,3)		*K_coef_list(359)	;
KME2_FADH_mit	 = 	K(106,1)		*K_coef_list(360)	;
KME2_ADP_mit	 = 	K(106,2)		*K_coef_list(361)	;
KME2_Pi_mit	 = 	K(106,3)		*K_coef_list(362)	;
KME3_NADPH_mit	 = 	K(107,1)		*K_coef_list(363)	;
KME3_ADP_mit	 = 	K(107,2)		*K_coef_list(364)	;
KME3_Pi_mit	 = 	K(107,3)		*K_coef_list(365)	;
KM_CIT_sink_cyt	 = 	K(108,1)		*K_coef_list(366)	;
KM_OG_sink_cyt	 = 	K(109,1)		*K_coef_list(367)	;
KM_TCAT_PYR_cyt	 = 	K(110,1)		*K_coef_list(368)	;
KM_TCAT_OAA_cyt	 = 	K(111,1)		*K_coef_list(369)	;
KM_TCAT_MAL_mit	 = 	K(111,2)		*K_coef_list(370)	;
KE_TCAT_OMT_mit	 = 	K(111,3)		*K_coef_list(371)	;
KM_TCAT_OAA_cyt	 = 	K(112,1)		*K_coef_list(372)	;
KM_TCAT_CIT_mit	 = 	K(113,1)		*K_coef_list(373)	;
KM_TCAT_OG_mit	 = 	K(114,1)		*K_coef_list(374)	;
KM_NR_NO3_cyt	 = 	K(115,1)		*K_coef_list(375)	;
KM_NR_NADH_cyt	 = 	K(115,2)		*K_coef_list(376)	;
KM_NR_OG_cyt	 = 	K(115,3)		*K_coef_list(377)	;
KM_NiR_NO2_chl	 = 	K(116,1)		*K_coef_list(378)	;
KM_NiR_FDH_chl	 = 	K(116,2)		*K_coef_list(379)	;
KM_GS_NH4_chl	 = 	K(117,1)		*K_coef_list(380)	;
KM_GS_ATP_chl	 = 	K(117,2)		*K_coef_list(381)	;
KM_GS_GLU_chl	 = 	K(117,3)		*K_coef_list(382)	;
KM_GOGAT_GLN_chl	 = 	K(118,1)		*K_coef_list(383)	;
KM_GOGAT_OG_chl	 = 	K(118,2)		*K_coef_list(384)	;
KM_GOGAT_FDH_chl	 = 	K(118,3)		*K_coef_list(385)	;
KE_DiT1_chl	 = 	K(119,1)		*K_coef_list(386)	;
KM_DiT1_OG_cyt	 = 	K(119,2)		*K_coef_list(387)	;
KM_DiT1_MAL_chl	 = 	K(119,3)		*K_coef_list(388)	;
KE_DiT2_chl	 = 	K(120,1)		*K_coef_list(389)	;
KM_DiT2_MAL_cyt	 = 	K(120,2)		*K_coef_list(390)	;
KM_DiT2_GLU_chl	 = 	K(120,3)		*K_coef_list(391)	;
KE_NO2T_chl	 = 	K(121,1)		*K_coef_list(392)	;




KM_NO2T_NO2_cyt	 = 	K(121,2)		*K_coef_list(393)	;
KE_NH4T_mit	 = 	K(122,1)		*K_coef_list(394)	;
KM_NH4T_NH4_mit	 = 	K(122,2)		*K_coef_list(395)	;
KE_NH4T_chl	 = 	K(123,1)		*K_coef_list(396)	;
KM_NH4T_NH4_cyt	 = 	K(123,2)		*K_coef_list(397)	;
KE_NO3T_cell	 = 	K(124,1)		*K_coef_list(398)	;
KM_NO3T_NO3_out	 = 	K(124,2)		*K_coef_list(399)	;
KE_NH4T_cell	 = 	K(125,1)		*K_coef_list(400)	;
KM_NH4T_NH4_out	 = 	K(125,2)		*K_coef_list(401)	;
KE_NH4T_sink_cyt	 = 	K(126,1)		*K_coef_list(402)	;
KM_NH4T_NH4_sink	 = 	K(126,2)		*K_coef_list(403)	;
KM_GPT_GLU_cyt	 = 	K(127,1)		*K_coef_list(404)	;
KM_GPT_PYR_cyt	 = 	K(127,2)		*K_coef_list(405)	;
KM_GPT_OG_cyt	 = 	K(127,3)		*K_coef_list(406)	;
KM_GPT_ALA_cyt	 = 	K(127,4)		*K_coef_list(407)	;
KE_GPT_cyt	 = 	K(127,5)		*K_coef_list(408)	;
KM_GOT_GLU_cyt	 = 	K(128,1)		*K_coef_list(409)	;
KM_GOT_OAA_cyt	 = 	K(128,2)		*K_coef_list(410)	;
KM_GOT_OG_cyt	 = 	K(128,3)		*K_coef_list(411)	;
KM_GOT_ASP_cyt	 = 	K(128,4)		*K_coef_list(412)	;
KE_GOT_cyt	 = 	K(128,5)		*K_coef_list(413)	;
KM_GLU_sink	 = 	K(129,1)		*K_coef_list(414)	;
KM_ALA_sink	 = 	K(130,1)		*K_coef_list(415)	;
KM_ASP_sink	 = 	K(131,1)		*K_coef_list(416)	;
KM_GLN_sink	 = 	K(132,1)		*K_coef_list(417)	;
KM_NO2_sink	 = 	K(133,1)		*K_coef_list(418)	;
KM132_mtlTHF	 = 	K(134,	1)	*K_coef_list(419)	;
KM132_GLY	 = 	K(134,	2)	*K_coef_list(420)	;
KE132	 = 	K(134,	3)	*K_coef_list(421)	;
K_f1	 = 	K(135,	1)	*K_coef_list(422)	;
KMT_FOA	 = 	K(136,	1)	*K_coef_list(423)	;
KET_FOA	 = 	K(136,	2)	*K_coef_list(424)	;
KMf2_ATP	 = 	K(137,	1)	*K_coef_list(425)	;
KMf2_FOA	 = 	K(137,	2)	*K_coef_list(426)	;
KMf2_THF	 = 	K(137,	3)	*K_coef_list(427)	;
KMf2_ADP	 = 	K(137,	4)	*K_coef_list(428)	;
KMf2_Pi	 = 	K(137,	5)	*K_coef_list(429)	;
KMf2_forTHF	 = 	K(137,	6)	*K_coef_list(430)	;
KIf2_ADP	 = 	K(137,	7)	*K_coef_list(431)	;
KMf3_forTHF	 = 	K(138,	1)	*K_coef_list(432)	;
KMf3_mtnTHF	 = 	K(138,	2)	*K_coef_list(433)	;
KEf3	 = 	K(138,	3)	*K_coef_list(434)	;
KMf4_NADH	 = 	K(139,	1)	*K_coef_list(435)	;
KMf4_mtnTHF	 = 	K(139,	2)	*K_coef_list(436)	;
KE_NO3T_sink_cyt	 = 	K(140,	1)	*K_coef_list(437)	;
KM_NO3T_NO3_sink	 = 	K(140,	2)	*K_coef_list(438)	;




%% calvin-cycle

%Rate equations of each eanzyme and transport process

% 1	Rubisco	RuBP+CO2<->2PGA
ATPreg = ATP_chl/3;
ATPreg = PGA_chl/3;
V1Reg = 1+PGA_chl/KI11+FBP_chl/KI12+SBP_chl/KI13 + Pi_chl/KI14+NADPH_chl/KI15;
tmp = V1 * RUBP_chl/(RUBP_chl+KM13*V1Reg)/(1+GOA_cyt/(GOA_cyt+0.1));% GOA can inhibit Rubisco activity by inhibit Rubisco activation "Leegood RC, Lea PJ, Adcock MD, Hausler RE. The regulation and control of photorespiration. Journal of Experimental Botany 1995; 46:1397-1414."
v1 = tmp*CO2_chl/(CO2_chl+KM11*(1+O2_chl/KM12));

if RUBP_chl<V1/2.5/30
    v1 = v1 * RUBP_chl/(V1/2.5/30);
end

% 2	PGA+ATP <-> ADP + DPGA
KM2_ATP_temp = KM2_ATP*(1 + ADP_chl/KI2_ADP);
v2 = V2*(PGA_chl*ATP_chl - DPGA_chl*ADP_chl/KE2)/(KM2_ATP_temp*KM2_PGA*...
    (1 + PGA_chl/KM2_PGA + ATP_chl/KM2_ATP_temp + DPGA_chl/KM2_DPGA + ADP_chl/KM2_ADP + ...
    PGA_chl/KM2_PGA * ATP_chl/KM2_ATP_temp + DPGA_chl/KM2_DPGA * ADP_chl/KM2_ADP));

% 3 DPGA + NADPH ---> GAP + NADP + Pi

v3 = V3 * DPGA_chl * NADPH_chl/((DPGA_chl+KM31a)*(NADPH_chl+KM32b));

% 4 GAP_chl <---> DHAP     EC 5.3.1.1

KM4_GAP = KM4_GAP_temp*(1 + RUBP_chl/KI4_RUBP + Pi_chl/KI4_Pi + FBP_chl/KI4_FBP + PGA_chl/KI4_PGA + PGCA_chl/KI4_PGCA);
v4 = V4 * (GAP_chl - DHAP_chl/KE4)/(KM4_GAP*(1 + GAP_chl/KM4_GAP + DHAP_chl/KM4_DHAP ));

% 5 GAP + DHAP <---> FBP
v5 = V5 * (GAP_chl * DHAP_chl-FBP_chl/KE5)/((KM51*KM52)*(1+GAP_chl/KM51+DHAP_chl/KM52+FBP_chl/KM53+GAP_chl*DHAP_chl/(KM51*KM52)));

% 6 FBP <---> F6P + Pi
v6 = V6 * (FBP_chl-F6P_chl * Pi_chl/KE6)/(FBP_chl + KM61*(1+F6P_chl/KI61+Pi_chl/KI62));


Den = 1 + (1+GAP_chl/Km5gap)*(F6P_chl/Km8f6p+S7P_chl/Km8s7p)+GAP_chl/Km8gap + 1/Km8p5p*(Xu5P_chl*(1+E4P_chl*Ri5P_chl/Km5p5p)+E4P_chl+Ri5P_chl);
% 7 F6P + GAP <--->E4P + Xu5P
v7 = V7 * (F6P_chl * GAP_chl *KE57 - E4P_chl * Xu5P_chl)/(Km8p5p*Km5p5p*Den);

% 8 DHAP + E4P <---> SBP
v8 = V8 * (DHAP_chl *E4P_chl-SBP_chl/KE8)/((E4P_chl+KM82)*(DHAP_chl + KM81));

% 9 SBP <---> S7P + Pi
v9 = (V9 /(1 + S7P_chl/KI9_S7P + GCEA_chl/KI9_GCEA + PGCA_chl/KI9_PGCA))* (SBP_chl-Pi_chl * S7P_chl/KE9) /(SBP_chl + KM9*(1+Pi_chl/KI9));

% 10 S7P + GAP <---> Xu5P + Ri5P
v10 = V7 * (S7P_chl * GAP_chl * KE810 - Xu5P_chl * Ri5P_chl)/(Km8p5p*Km5p5p*Den);

% Ri5P_chl <---> RU5P_chl     EC 5.1.3.4
V11 = V11_temp*(1+RUBP_chl/KA11_RUBP);
v11 = V11*(Ri5P_chl - Ru5P_chl/KE11)/(KM11_Ri5P *(1 + Ri5P_chl/KM11_Ri5P + Ru5P_chl/KM11_Ru5P));

% Xu5P_chl <---> Ru5P_chl     EC 5.3.1.16
v12 = V12*(Xu5P_chl - Ru5P_chl/KE12)/(KM12_Xu5P*(1+Xu5P_chl/KM12_Xu5P + Ru5P_chl/KM12_Ru5P));

% 13 Ru5P + ATP <---> RUBP
v13 = V13 * (ATP_chl * Ru5P_chl-ADP_chl * RUBP_chl/KE13)/((ATP_chl*(1+ADP_chl/KI134) + KM132*(1+ADP_chl/KI135))*(Ru5P_chl+KM131*(1+PGA_chl/KI131+RUBP_chl/KI132+Pi_chl/KI133)));

% 16 ADP + Pi <---> ATP
V16_ATP_synthesis = min(V16,ATP_yield*J);
v16 = V16_ATP_synthesis * (ADP_chl * Pi_chl-ATP_chl/KE16)/(KM161*KM162 * (1+ADP_chl/KM161 + Pi_chl/KM162 + ATP_chl/KM163 + ADP_chl * Pi_chl /(KM161 * KM162)));

% FD_chl ----> FDH_chl
V17_FDH_synthesis = min(V17,NADPH_yield*J);
v17 = V17_FDH_synthesis*(FD_chl - FDH_chl/KE17)/(KM17_FD*(1 + FD_chl/KM17_FD + FDH_chl/KM17_FDH));

% 18 2*FDH + NADP ----> 2*FD + NADPH
KM18_FDH = 0.01 ; 
KM18_NADP = 0.00772 ; 
KE18 = 10; 
v18 = V18*(FDH_chl*NADP_chl - FD_chl*NADPH_chl/KE18)/((KM18_FDH + FDH_chl)*(KM18_NADP + NADP_chl));
% 21 F6P_chl <----> G6P_chl   EC 5.3.1.9  PGI
Ki_starch1_E4P = 0.1; % It is inhibited by E4P which is one of substrates in the Calvin-Benson cycle. The Ki of Ery4P for plastid isoform being in the range of 0.4 to 4 uM(Kelly and Latzko, 1980;Backhausen et al., 1997). 
KM_starch1_F6P_temp = KM_starch1_F6P;%*(1 + E4P_chl/Ki_starch1_E4P);
v_starch1 = V_starch1*(F6P_chl - G6P_chl/KE_starch1)/(KM_starch1_F6P_temp*(1+F6P_chl/KM_starch1_F6P_temp+G6P_chl/KM_starch1_G6P));

% 22 G6P_chl <---> G1P_chl   EC 5.4.2.2
v_starch2 = V_starch2*(G6P_chl-G1P_chl/KE_starch2)/(KM_starch2_G6P*(1 + G6P_chl/KM_starch2_G6P + G1P_chl/KM_starch2_G1P));

% 23 ATP + G1P <---> ADPG + PPi
V23_temp = V23*(1 + PGA_chl/KA23_PGA)/(1 + Pi_chl/KI23_Pi);%PGA_chl/ Pi_chl;%;
v23 = V23_temp*(ATP_chl * G1P_chl - ADPG_chl * PPi_chl/KE23)/...
    (KM231 * KM232 * (1 + ATP_chl/KM232 + G1P_chl/KM231 + ATP_chl * G1P_chl/(KM231 * KM232) + ADPG_chl/KM233 + PPi_chl/KM234 + ADPG_chl * PPi_chl/(KM233 * KM234) ));

% 24 ADPG ---> starch_Pre
v24num = V24 * (ADPG_chl);                % Similar to the argument for reaction 23. The control of homeostasis might be better enforced at the point of reaction 23.
v24dem = KM241 * (1+ ADPG_chl/KM241);

v24 = v24num/v24dem;

% 25 Starch ---> Hex6P
v25 = V25max * (1- RUBP_chl/MaxCoeff) * Pi_chl^3/(Pi_chl^3 + KM25_Pi);%1);

%% Reactions did not work in this model
% v_g15_cyt 
v26 =0;

% Starch_pre ---> Starch
v27 = 0;





% Glucose_chl <---> Glucose_cyt

v_GLUCOSE_ex_chl = 0;

%% TPT
% DHAP_chl <---> DHAP_cyt
Temp_Pi_ex = Pi_cyt/(KM313*(1 + Pi_cyt/KM313));
v31 = V31 * Temp_Pi_ex* (DHAP_chl-DHAP_cyt/0.8);

% PGA_chl <---> PGA_cyt
v32 = V32 * Temp_Pi_ex* (PGA_chl - PGA_cyt/0.5);

% GAP_chl <---> GAP_cyt
v33 = V33 * Temp_Pi_ex* (GAP_chl - GAP_cyt/0.8);

%% Photorespiration
% Reaction: 111: RUBP+O2<-->PGlycolate + PGA
KR = 0.02;           % Michaelis constant for RUBP
KC = KM11;
KO = KM12;
V111 = 0.24 * V1;

V111t = V111*RUBP_chl/(RUBP_chl+KR*V1Reg);
v111 = V111t * O2_chl/(O2_chl+KO*(1+CO2_chl/KC));
if RUBP_chl < (V1/30)/2.5
    v111 = v111 * (2.5 * RUBP_chl/(V1/30));
end

% 112 PGCA ---> GCA + Pi
v112 = V112 * PGCA_chl /(PGCA_chl + KM112*(1+GCA_chl/KI1122)*(1+Pi_chl/KI1121));

% 113  : Gcea+ATP <--> ADP + PGA
v113 = V113 * (ATP_chl * GCEA_chl - ADP_chl * PGA_chl/KE113)/((ATP_chl + KM1131*(1 + PGA_chl/KI113))*(GCEA_chl + KM1132)); % This is the old version.

% 121 GCA + O2 ---> H2O2 + GOA
KM122 = 0.33;
v121 = V121 * (GCA_cyt-GOA_cyt/10)/((GCA_cyt + KM121)*(GOA_cyt+KM122));

% 122 GOA_cyt + SERine --> HPR + Gly
v122 = V122 * (GOA_cyt * SER_cyt - HPR_cyt * GLY_cyt/KE122)/((GOA_cyt+KM1221)*(SER_cyt + KM1222));

% 123 HPR + NADH <---> GCEA + NAD
v123 = V123 * (HPR_cyt *NADH_cyt-GCEA_cyt * NAD_cyt/KE123)/((HPR_cyt+KM123*(1+HPR_cyt/KI123))*(NADH_cyt + KM1232));

% 124 GOA + GLU <--->OG + GLY
v124 = V124 * (GOA_cyt * GLU_cyt - OG_cyt * GLY_cyt/KE124)/((GOA_cyt + KM1241)*(GLU_cyt + KM1242*(1+GLY_cyt/KI1221)));

% 131 2*Gly + NADH <---> Ser + NADH + CO2 + NH4
% GDC EC: 2.1.2.10: glycine + NAD + THF ----> mtlTHF + NADH + CO2 + NH3
KM131_GLY = KM1311*(1 + SER_mit/KI1311);
KM131_NAD = KM1312*(1 + NADH_mit/KI1312);
v131=(V131*GLY_mit*NAD_mit*THF_mit)/((KM131_GLY+GLY_mit )*(KM131_NAD+NAD_mit )*(KM131_THF+THF_mit ) );

% SHMT EC:2.1.2.1 : glycine + mtlTHF <----> THF + serine
v132=(V132*GLY_mit*mtlTHF_mit - THF_mit*SER_mit/KE132)/((KM132_mtlTHF + mtlTHF_mit )*(KM132_GLY + GLY_mit ) );

%%%%%%%%%%%%  Formate metabolism %%%%%%%%%%%%%%%%%%%%%
% Glyoxylate + H2O2 ----> H2O + CO2 + FOA бн(cytosol)
vf1=(K_f1*GOA_cyt*H2O2_per)/(CO2_cyt*FOA_per)  ;

% FOA_per ----> FOA_mit
vT_FOA=VT_FOA*(FOA_per-FOA_mit/KET_FOA )/(FOA_per+KMT_FOA );

% Formate synthetase EC 6.3.4.3 : FOA + ATP + THF <----> ADP + Pi + For-THF бн(mitochondria)

vf2=Vf2_FS*(FOA_mit*ATP_mit*THF_mit)/((ATP_mit+KMf2_ATP )*(FOA_mit+KMf2_FOA )*(THF_mit+KMf2_THF));

% CYC: forTHF ----> mtnTHF + H2O бн(mitochondria)  %10-methenylTHF cyclohydrolase (EC 3.5.4.9)
vf3=Vf3_CYC*(forTHF_mit - mtnTHF_mit/KEf3)/(forTHF_mit+KMf3_forTHF );

% DHY: mtnTHF + NADPH ----> NADP + mtlTHF бн(mitochondria)  %5,10-methylene-THF dehydrogenase (EC 1.5.1.5)
vf4=Vf4_DHY*(mtnTHF_mit*NADH_mit)/((KMf4_mtnTHF+mtnTHF_mit )*(KMf4_NADH+NADH_mit));


% GCA_chl <---> GCA_per
v2out = V2T * (GCA_chl/(GCA_chl + KM1012*(1+GCEA_chl/KI1012)) - GCA_cyt/(GCA_cyt + KM1012*(1+GCEA_cyt/KI1012)));   % Competive inhibition

% GCEA_per <---> GCEA_chl
v1in = V1T *(GCEA_cyt/(GCEA_cyt + KM1011 *(1+ GCA_cyt/KI1011))-GCEA_chl /(GCEA_chl + KM1011*(1+GCA_chl/KI1011)));  % Competive inhibition

% Gly_cyt <---> Gly_mit
v_GlyT_mit = V_GlyT_mit *(GLY_cyt/(GLY_cyt + KM_GlyT_mit) - GLY_mit/(GLY_mit + KM_GlyT_mit)); 

% Ser_mit <---> Ser_cyt
v_SerT_mit = V_SerT_mit *(SER_mit/(SER_mit + KM_SerT_mit) - SER_cyt/(SER_cyt + KM_SerT_mit)); 


%% PGA_Branch
% G_chl_1:	PGA<--->P2GA
v_gchl1  =Vm_gchl1*(PGA_chl  - (P2GA_chl)/(KE_gchl1 ))/(KM_gchl11*(1+(PGA_chl)/(KM_gchl11 )+ (P2GA_chl)/(KM_gchl12 )) );

% G_chl_2:	P2GA<--->PEP
v_gchl2  = Vm_gchl2  *( P2GA_chl-PEP_chl/KE_gchl2 )/(KM_gchl22*(1+P2GA_chl/KM_gchl21+PEP_chl/KM_gchl22 ));

% G_chl_3 :	PEP + HCO3 <---> OAA + Pi
Temp_gchl3 = Vm_gchl3*(1+G6P_chl/KA_PEPC_G6P_chl)/((1+GLU_chl/KI_PEPC_GLU_chl)*(1 + MAL_chl/KI_PEPC_MAL_chl)*(1 + ASP_chl/KI_PEPC_ASP_chl));
v_gchl3= Temp_gchl3*HCO3_chl*PEP_chl/((PEP_chl+KM_gchl31 )*(HCO3_chl+KM_gchl32));

% G_chl_5 :	H + CO2 <---> HCO3
v_gchl5 = (Vm_gchl5 * CO2_chl*H_chl)/((KM_gchl51 + CO2_chl)*(KM_gchl52 + H_chl));

% PEP_chl ---> sink
v_gchl_PEP_sink  =Vm_gchl7*PEP_chl^2/(KM_gchl7+PEP_chl^2);

% MAL_chl ---> sink
v_gchl_MAL_sink  =Vm_gchl8*MAL_chl/(KM_gchl8+MAL_chl);

% PPT
v_PPT_chl = 0;

 Vmax_gchl4 = Vm_gchl4;
Temp_gchl4 = 1+(OAA_chl)/(KM_gchl41 )  +(NADPH_chl)/(KM_gchl42 )+  (MAL_chl)/(KM_gchl43 )+  (NADP_chl)/(KM_gchl44 )+(OAA_chl)/(KM_gchl41 )*(NADPH_chl)/(KM_gchl42 )+  (MAL_chl)/(KM_gchl43 )*  (NADP_chl)/(KM_gchl44 );
v_gchl4  =  (Vmax_gchl4  *  OAA_chl*NADPH_chl)/(KM_gchl41  * KM_gchl42  * Temp_gchl4)-(Vmax_gchl4*MAL_chl*NADP_chl/KE_gchl4 )/(KM_gchl43 *KM_gchl44*Temp_gchl4);

%      OAA/MAL shuttle from prevous model. But it's not work in this model
% KM_MAL	=	2.7;%2.7	;	%	mM	Flux	Control	of	the	Malate	Valve	in	Leaf	Cells
% KM_OAA	=	0.17/10;%0.17;	;	%	mM	Flux	Control	of	the	Malate	Valve	in	Leaf	Cells
% V_MAL	=	2*30;%	% G_chl_6:	MAL exchange with OAA 				Flux	Control	of	the	Malate	Valve	in
% V_OAA	=	2*30;%	% G_chl_6:	MAL exchange with OAA 				Flux	Control	of	the	Malate	Valve	in
% 
% Temp_MAL_chl  =(MAL_chl)/(KM_MAL );	Temp_MAL_cyt  =(MAL_cyt)/(KM_MAL );
% Temp_OAA_chl  =OAA_chl/(KM_OAA );	    Temp_OAA_cyt  =OAA_cyt/(KM_OAA );
% S1 = V_OAA * Temp_OAA_chl  + V_MAL*Temp_MAL_chl;
% S2 = V_OAA * Temp_OAA_cyt  + V_MAL*Temp_MAL_cyt;
% S3 = Temp_OAA_chl  + Temp_MAL_chl;
% S4 = Temp_OAA_cyt  +Temp_MAL_cyt;
% v_OMT_chl  =(V_OAA*Temp_MAL_chl*S2 - V_MAL*Temp_MAL_cyt*S1)/(S1+S2+0.5*(S1*S4+S2*S3));

v_OMT_chl = Vm_MOT * (MAL_chl*OAA_cyt - MAL_cyt*OAA_chl/KE_OMT_chl)/((KM_MOT_MAL_chl + MAL_chl)*(KM_MOT_OAA_cyt+ OAA_cyt));

%% GT
% G3 DHAPc <---> GAPc
v_g3_cyt=  ((Vmg3_cyt/(1 + P2GA_cyt/KIg3_P2GA_cyt))*(DHAP_cyt-GAP_cyt/KE_g3_cyt  ))/(KMg3_DHAP_cyt *(1+DHAP_cyt/KMg3_DHAP_cyt  +GAP_cyt/KMg3_GAP_cyt ) );

%51	DHAPc + GAPc <-----> FBPc;
v_51_cyt = (Vm51_cyt*(DHAP_cyt* GAP_cyt-FBP_cyt/KE_51_cyt ))/(KM51_DHAP_cyt*KM51_GAP_cyt*(1+  DHAP_cyt/KM51_DHAP_cyt+  GAP_cyt/KM51_GAP_cyt +(DHAP_cyt/KM51_DHAP_cyt) * (GAP_cyt/KM51_GAP_cyt )+ FBP_cyt/KM51_FBP_cyt  ));

%52	FBPc -----> F6Pc + Pic
v_52_cyt=  (Vm52_cyt*(FBP_cyt - (F6P_cyt*Pi_cyt)/KE_52_cyt))/((KM52_FBP_cyt*(1+F26BP_cyt/KI52_F26BP_cyt)*(1 + FBP_cyt/(KM52_FBP_cyt*(1+F26BP_cyt/KI52_F26BP_cyt)) + Pi_cyt/KM52_Pi_cyt + F6P_cyt/KM52_F6P_cyt + (Pi_cyt*F6P_cyt)/(KM52_Pi_cyt*KM52_F6P_cyt)))); ...*(1+F26BP_cyt/KI52_F26BP_cyt)

%53	F6Pc <-----> G6Pc

%54	G6Pc <-----> G1Pc

%55%	G1Pc + UTPc <-----> PPic + UDPGc
Temp55_cyt = 1+G1P_cyt/KM55_G1P_cyt +UTP_cyt/KM55_UTP_cyt + PPi_cyt/KM55_PPi_cyt +UDPG_cyt/KM55_UDPG_cyt +  (G1P_cyt/KM55_G1P_cyt)*(UTP_cyt/KM55_UTP_cyt)+(PPi_cyt/KM55_PPi_cyt)*(UDPG_cyt/KM55_UDPG_cyt);

v_55_cyt =  (Vm55_cyt*(G1P_cyt*UTP_cyt-(PPi_cyt*UDPG_cyt)/KE_55_cyt )  )/(KM55_G1P_cyt *KM55_UTP_cyt *Temp55_cyt);


%56%	UDPGc + F6Pc <-----> SUCPc + UDPc
KM56_UDPG_cyt_temp = KM56_UDPG_cyt ;%* (1 + Pi_cyt/11)/(1 + G6P_cyt/4);

Temp56_cyt= 1+ UDPG_cyt/KM56_UDPG_cyt_temp +  F6P_cyt/KM56_F6P_cyt+  SUCP_cyt/KM56_SUCP_cyt+ UDP_cyt/KM56_UDP_cyt + (UDPG_cyt/KM56_UDPG_cyt_temp) * ( F6P_cyt/KM56_F6P_cyt) + (SUCP_cyt/KM56_SUCP_cyt) * ( UDP_cyt/KM56_UDP_cyt) ;

v_56_cyt=  (Vm56_cyt*(UDPG_cyt*F6P_cyt- (SUCP_cyt*UDP_cyt)/KE_56_cyt ))/(KM56_UDPG_cyt_temp *KM56_F6P_cyt *Temp56_cyt );

%57%	SUCPc <-----> Pic + SUCc
v_57_cyt= (Vm57_cyt*(SUCP_cyt-(Pi_cyt*SUC_cyt)/KE_57_cyt ))/(KM57_SUCP_cyt*(1+SUCP_cyt/KM57_SUCP_cyt + Pi_cyt/KM57_Pi_cyt + SUC_cyt/KM57_SUC_cyt + (Pi_cyt/KM57_Pi_cyt) * (SUC_cyt/KM57_SUC_cyt ) ));




%58%	F26BPc ----> F6Pc + Pic
v_58_cyt=  (Vm58_cyt*F26BP_cyt)/...
    ((1+ Pi_cyt/KI58_Pi_cyt )*(KM58_F26BP_cyt*(1+ F6P_cyt/KI58_F6P_cyt + FBP_cyt/KI58_FBP_cyt)+F26BP_cyt ) );

%59%	F6Pc + ATPc ----> F26BPc + ADPc
Vm59_cyt_temp =Vm59_cyt*(1+ Pi_cyt/KA59_Pi_cyt );

KM59_F6P_cyt_temp =KM59_F6P_cyt*(1+PEP_cyt/KI59_PEP_cyt + DHAP_cyt/KI59_DHAP_cyt +PGA_cyt/KI59_PGA_cyt );
KM59_ATP_cyt_temp =KM59_ATP_cyt*(1+PPi_cyt/KI59_PPi_cyt );

Temp_59_cyt = 1 + F6P_cyt/KM59_F6P_cyt_temp + ATP_cyt/KM59_ATP_cyt_temp  + ADP_cyt/KM59_ADP_cyt + F26BP_cyt/KM59_F26BP_cyt + (F6P_cyt/KM59_F6P_cyt_temp) * (ATP_cyt/KM59_ATP_cyt_temp)  + (ADP_cyt/KM59_ADP_cyt) * (F26BP_cyt/KM59_F26BP_cyt);
v_59_cyt= (Vm59_cyt_temp*(F6P_cyt*ATP_cyt-F26BP_cyt*ADP_cyt/KE_59_cyt))/((KM59_F6P_cyt_temp *KM59_ATP_cyt_temp )*Temp_59_cyt) ;

%60%	ATPc + UDPc <-----> UTPc + ADPc
Temp60_cyt=1+ATP_cyt/KM60_ATP_cyt+UDP_cyt/KM60_UDP_cyt +UTP_cyt/KM60_UTP_cyt +ADP_cyt/KM60_ADP_cyt +ATP_cyt/KM60_ATP_cyt*UDP_cyt/KM60_UDP_cyt +UTP_cyt/KM60_UTP_cyt *ADP_cyt/KM60_ADP_cyt  ;

v_60_cyt=(Vm60_cyt*(ATP_cyt*UDP_cyt - (UTP_cyt*ADP_cyt)/KE_60_cyt))/((KM60_ATP_cyt*KM60_UDP_cyt )*Temp60_cyt) ;

% 61 PPi---->Pi
v_61_cyt = Vm61_cyt*PPi_cyt/(KM61_PPi_cyt + PPi_cyt);

%62%	SUCc -----> Sink
v_62_cyt=  (Vm62_cyt*SUC_cyt)/(KM62_SUC_cyt +SUC_cyt )  ;

%G91	F6P + PPi <-----> FBP + Pi
	
KMg91_PPi_cyt_temp = KMg91_PPi_cyt*(1+Pi_cyt/KIg91_Pi_cyt);
KMg91_F6P_cyt_temp = KMg91_F6P_cyt*(1+PEP_cyt/KIg91_PEP_cyt);
Tempg91_cyt  =1+F6P_cyt/KMg91_F6P_cyt_temp+  PPi_cyt/KMg91_PPi_cyt_temp+  FBP_cyt/KMg91_FBP_cyt  +  Pi_cyt/KMg91_Pi_cyt  + ( F6P_cyt/KMg91_F6P_cyt_temp) * ( PPi_cyt/KMg91_PPi_cyt_temp) +  (FBP_cyt/KMg91_FBP_cyt )* (Pi_cyt/KMg91_Pi_cyt);

Vmg91_cyt_temp= Vmg91_cyt*(1+ F26BP_cyt/KAg91_F26BP_cyt ) ;

v_g91_cyt=Vmg91_cyt_temp*(F6P_cyt*PPi_cyt-FBP_cyt*Pi_cyt/KE_g91_cyt)/(KMg91_F6P_cyt_temp *KMg91_PPi_cyt_temp*Tempg91_cyt);

%G92	F6P + ATP -----> FBP + ADP
Vmg92_cyt_temp=Vmg92_cyt*(1+Pi_cyt)/(KAg92_Pi_cyt )   ;
KMg92_F6P_cyt_temp= ( KMg92_F6P_cyt /(1+Pi_cyt/KAg92_Pi_cyt  ) )*(1+PEP_cyt/KIg92_PEP_cyt  )*(1+P2GA_cyt/KIg92_P2GA_cyt );
KMg92_ATP_cyt_temp= KMg92_ATP_cyt*(1+ PPi_cyt/KIg92_PPi_cyt );
v_g92_cyt =  (Vmg92_cyt_temp*F6P_cyt*ATP_cyt)/((KMg92_F6P_cyt_temp+F6P_cyt )*(KMg92_ATP_cyt_temp+ATP_cyt ) );

%G10	SUC -----> FRU + GLUCOSE

v_g10_cyt =  (Vmg10_cyt*SUC_cyt)/(KMg10_SUC_cyt +SUC_cyt );

%G111	FRU + ATP -----> F6P + ADP
v_g111_cyt =(Vmg111_cyt*FRU_cyt*ATP_cyt)/((KMg111_FRU_cyt + FRU_cyt )*(KMg111_ATP_cyt+ATP_cyt ));

%G112	GLUCOSE + ATP -----> G6P + ADP
v_g112_cyt =  (Vmg112_cyt*GLUCOSE_cyt*ATP_cyt)/((KMg112_GLUCOSE_cyt + GLUCOSE_cyt )*(KMg112_ATP_cyt +ATP_cyt ) );

%G13	SUC + UDP <-----> FRU + UDPG
Tempg13_cyt=1+  SUC_cyt/KMg13_SUC_cyt +  UDP_cyt/KMg13_UDP_cyt +  FRU_cyt/KMg13_FRU_cyt  +  UDPG_cyt/KMg13_UDPG_cyt  +(SUC_cyt/KMg13_SUC_cyt ) *(UDP_cyt/KMg13_UDP_cyt)  + ( FRU_cyt/KMg13_FRU_cyt)  * ( UDPG_cyt/KMg13_UDPG_cyt ) ;

v_g13_cyt =(Vmg13_cyt*(SUC_cyt*UDP_cyt-(FRU_cyt*UDPG_cyt/KE_g13_cyt ) ))/(KMg13_SUC_cyt *KMg13_UDP_cyt *Tempg13_cyt );

% %G14	G6P_chl + Pi_cyt <-----> G6P_cyt + Pi_chl
KE_g15_Trans	=	50	;

KMg15_G1P_chl	=	10	;
KMg15_Pi_cyt	=	5	;
KMg15_G1P_cyt	=	5	;
KMg15_Pi_chl	=	5	;

Vmg15_Trans	=	0;

Tempg15_Trans=1+G1P_chl  /KMg15_G1P_chl  +Pi_cyt/KMg15_Pi_cyt  +G1P_cyt/KMg15_G1P_cyt  +Pi_chl/KMg15_Pi_chl  +(G1P_chl  /KMg15_G1P_chl)  *(Pi_cyt/KMg15_Pi_cyt)  +(G1P_cyt/KMg15_G1P_cyt)  *(Pi_chl/KMg15_Pi_chl)  ;

v_g15_cyt =  (Vmg15_Trans*(G1P_chl*Pi_cyt-(G1P_cyt*Pi_chl/KE_g15_Trans ) ))/(KMg15_G1P_chl *KMg15_Pi_cyt *Tempg15_Trans  );





%G41 :	GAPc + NADc + Pic <---> DPGAc + NADHc + 2Hc

Tempg41_cyt = 1+GAP_cyt/KMg41_GAP_cyt  +NAD_cyt/KMg41_NAD_cyt  +Pi_cyt/KMg41_Pi_cyt  +DPGA_cyt/KMg41_DPGA_cyt  +NADH_cyt/KMg41_NADH_cyt  +( GAP_cyt/KMg41_GAP_cyt)  *(NAD_cyt/KMg41_NAD_cyt ) +(NAD_cyt/KMg41_NAD_cyt ) *(Pi_cyt/KMg41_Pi_cyt ) +(GAP_cyt/KMg41_GAP_cyt)  *(Pi_cyt/KMg41_Pi_cyt)  +(GAP_cyt/KMg41_GAP_cyt)  *(NAD_cyt/KMg41_NAD_cyt)  *(Pi_cyt/KMg41_Pi_cyt)  +(DPGA_cyt/KMg41_DPGA_cyt)  *(NADH_cyt/KMg41_NADH_cyt);
v_g41_cyt =  (Vmg41_cyt*(GAP_cyt*NAD_cyt*Pi_cyt-(DPGA_cyt*NADH_cyt/KE_g41_cyt  )))/(KMg41_GAP_cyt *KMg41_NAD_cyt *KMg41_Pi_cyt *Tempg41_cyt );


%G42 :	DPAGc + ADPc <---> P3GAc + ATPc
Tempg42_cyt=1+DPGA_cyt/KMg42_DPGA_cyt  +ADP_cyt/KMg42_ADP_cyt  +PGA_cyt/KMg42_PGA_cyt  +ATP_cyt/KMg42_ATP_cyt  +(DPGA_cyt/KMg42_DPGA_cyt)  *( ADP_cyt/KMg42_ADP_cyt)  +(PGA_cyt/KMg42_PGA_cyt)  *(ATP_cyt/KMg42_ATP_cyt)  ; 

v_g42_cyt =  (Vmg42_cyt*(DPGA_cyt*ADP_cyt-(PGA_cyt*ATP_cyt/KE_g42_cyt ) ))/(KMg42_DPGA_cyt *KMg42_ADP_cyt *Tempg42_cyt );

%G5:	GAPc + NADPc + H2O ---> P3GAc + NADPHc + 2Hc
v_g5_cyt =(Vmg5_cyt*GAP_cyt*NADP_cyt)/((KMg5_GAP_cyt +GAP_cyt )*(KMg5_NADP_cyt +NADP_cyt ) );

%G6 :	P3GAc <---> P2GAc
v_g6_cyt=(Vmg6_cyt*(PGA_cyt-P2GA_cyt/KE_g6_cyt ) )/(KMg6_PGA_cyt*(1+PGA_cyt/KMg6_PGA_cyt +P2GA_cyt/KMg6_P2GA_cyt ) );

%G7 :	P2GAc <---> PEPc + H2Oc
v_g7_cyt =  (Vmg7_cyt*(P2GA_cyt-PEP_cyt/KE_g7_cyt  ))/(KMg7_P2GA_cyt *(1+P2GA_cyt/KMg7_P2GA_cyt  +PEP_cyt/KMg7_PEP_cyt ) );

%G81:	PEPc + ADPc + Hc ---> PYRc + ATPc
Vmg81_cyt = 9;% 2019-05-16
KMg81_PEP_cyt_temp =KMg81_PEP_cyt*(1+OAA_cyt/KIg81_OAA_cyt );
Vmg81_cyt_temp =(Vmg81_cyt*(1+ASP_cyt/KAg81_ASP_cyt  ))/((1+GLU_cyt/KIg81_GLU_cyt ) );
v_g81_cyt  = (Vmg81_cyt_temp*PEP_cyt*ADP_cyt)/((KMg81_PEP_cyt_temp+PEP_cyt )*(KMg81_ADP_cyt +ADP_cyt ) );

%G821:	PEPc + HCO3c ---> OAAc + Pic
light_activation_factor_PEPC = 1;
Vmg821_cyt_temp=  (Vmg821_cyt*(1+G6P_cyt/KAg821_G6P_cyt  ))/((1+MAL_cyt/KIg821_MAL_cyt )*(1+GLU_cyt/KIg821_GLU_cyt )*(1+ASP_cyt/KIg821_ASP_cyt ) )*light_activation_factor_PEPC;
KMg821_PEP_cyt_temp=  KMg821_PEP_cyt /(1+G6P_cyt/KAg821_G6P_cyt );
v_g821_cyt=  (Vmg821_cyt_temp*PEP_cyt*HCO3_cyt)/((KMg821_PEP_cyt_temp+PEP_cyt )*(KMg821_HCO3_cyt +HCO3_cyt));

%G822:	OAAc + NADHc + Hc <---> MALc + NADc
Tempg822_cyt=1+OAA_cyt/KMg822_OAA_cyt  +  NADH_cyt/KMg822_NADH_cyt  +MAL_cyt/KMg822_MAL_cyt  +NAD_cyt/KMg822_NAD_cyt  +OAA_cyt/KMg822_OAA_cyt  *  NADH_cyt/KMg822_NADH_cyt  +MAL_cyt/KMg822_MAL_cyt  *NAD_cyt/KMg822_NAD_cyt  ;
v_g822_cyt =  (Vmg822_cyt*(OAA_cyt*NADH_cyt-MAL_cyt*NAD_cyt/KE_g822_cyt  ))/(KMg822_OAA_cyt *KMg822_NADH_cyt *Tempg822_cyt );

% PPDK: PYR + 2*ATP ---> PEP + PPi + AMP
v_PPDK_cyt = Vm_PPDK_cyt * PYR_cyt * ATP_cyt/((KM_PPDK_PYR_cyt*(1 + PEP_cyt/KI_PPDK_PEP_cyt) + PYR_cyt)*(KM_PPDK_ATP_cyt + ATP_cyt));


%% Nitrogen assimilation
% Na1:NADH  + NO3- ---> NAD + NO2- in cytosol
v_Na1_cyt =  (VmNa1_cyt*(NO3_cyt * NADH_cyt*OG_cyt)*(MAL_cyt/(MAL_cyt + 4)))/((KMNa1_NO3_cyt + NO3_cyt)*(KMNa1_NADH_cyt + NADH_cyt)*(KMNa1_OG_cyt + OG_cyt));


%% TCA

KiT1_NADH_mit = 0.001/100;
KaT1_PYR_mit = 100;
KM_T12_temp = KMT1_NAD_mit*(1 + NADH_mit/KiT1_NADH_mit);
KM_T13_temp = KMT1_CoASH_mit*(1 + AcCoA_mit/KiT1_AcCoA_mit);

Vm_T1_temp = Vm_T1*(1 + PYR_mit/KaT1_PYR_mit)/((1 + NH4_mit/KiT1_NH4_mit)*(1 + ATP_mit/KiT1_ATP_mit));%/light_inhibition_factor_PDH;
v_T1 = Vm_T1_temp*(PYR_mit*NAD_mit*CoASH_mit)/((PYR_mit+KMT1_PYR_mit )*(NAD_mit+KM_T12_temp )*(CoASH_mit+KM_T13_temp));

% T2	AcCoA + OAA ----> CIT + CoASH
KMT2_OAA_mit = 0.0494/4;
v_T2 = Vm_T2*(AcCoA_mit*OAA_mit)/((AcCoA_mit+KMT2_AcCoA_mit )*(OAA_mit+KMT2_OAA_mit));

% T3	CIT <----> ICIT	
v_T3 = Vm_T3*(CIT_mit-ICIT_mit/KET3)/(KMT3_CIT_mit*(1+CIT_mit/KMT3_CIT_mit + ICIT_mit/KMT3_ICIT_mit ));

% T4_NAD	ICIT + NAD+ ---->OG + CO2 +NADH
Vm_T4_NAD_temp = Vm_T4_NAD;
KMT4_NAD_NAD_mit_temp = KMT4_NAD_NAD_mit*(1 + NADH_mit/KiT4_NAD_NADH_mit);
v_T4_NAD =  Vm_T4_NAD_temp*(ICIT_mit*NAD_mit)/((ICIT_mit+KMT4_NAD_ICIT_mit )*(NAD_mit+KMT4_NAD_NAD_mit_temp));

% T4_NADP	ICIT + NADP+ ----> OG + CO2 +NADPH(reversible)
v_T4_NADP =  0;

% T5	OG + NAD+ + CoASH ----> SuccCoA + CO2 + NADH
Vm_T5_temp = Vm_T5*5/(1 + NADH_mit/0.5); % shifted 2019-05-14
v_T5 = Vm_T5_temp*(OG_mit*NAD_mit*CoASH_mit)/((OG_mit+KMT5_OG_mit )*(NAD_mit+KMT6_NAD_mit )*(CoASH_mit+KMT5_CoASH_mit));

% T6	SuccCoA + ADP + Pi ----> Succ + CoASH + ATP	
KMT6_SuccCoA_mittemp = KMT6_SuccCoA_mit*(1 + CoASH_mit/KiT6_CoASH_mit)*(1 + KiT6_SUCC_mit);
Vm_T6_temp = Vm_T6*(1 + OG_mit/KaT6_OG_mit)/(1 + OAA_mit/KiT6_OAA_mit);
v_T6 = Vm_T6_temp*(SuccCoA_mit*ADP_mit*Pi_mit)/((SuccCoA_mit+KMT6_SuccCoA_mittemp)*(ADP_mit+KMT6_ADP_mit )*(Pi_mit+KMT6_Pi_mit));

% T7	Succ + FAD <----> FUM + FADH2
v_T7 = (Vm_T7* SUCC_mit*FAD_mit)/((KMT7_Succ_mit+ SUCC_mit)*(KMT7_FAD_mit + FAD_mit));

% T8	FUM + H2O <----> MAL
Vm_T8_temp = Vm_T8/((1 + OG_mit/KiT8_OG_mit)*(1 + PYR_mit/KiT8_PYR_mit)*(1 + AcCoA_mit/KiT8_AcCoA_mit));
v_T8 = Vm_T8_temp*(FUM_mit-MAL_mit/KE_T8 )/(KMT8_MAL_mit*(1 +FUM_mit/KMT8_FUM_mit+MAL_mit/KMT8_MAL_mit ) ) ;

% T9	MAL + NAD+ <----> OAA + NADH
v_T9 = Vm_T9*(MAL_mit*NAD_mit - OAA_mit*NADH_mit/KE_T9)/(KMT9_MAL_mit*KMT9_NAD_mit* (1 + MAL_mit/KMT9_MAL_mit + NAD_mit/KMT9_NAD_mit + OAA_mit/KMT9_OAA_mit + NADH_mit/KMT9_NADH_mit +( MAL_mit/KMT9_MAL_mit) * (NAD_mit/KMT9_NAD_mit) + (OAA_mit/KMT9_OAA_mit) * (NADH_mit/KMT9_NADH_mit)));

% T10	MAL + NAD+ ----> PYR + NADH + CO2
KMT10_MAL_mittemp =  KMT10_MAL_mit/(1 + CoASH_mit/KaT10_CoASH_mit);
KMT10_NAD_mit_temp = KMT10_NAD_mit/(1 + CoASH_mit/KaT10_CoASH_mit);
Vm_T10_temp = Vm_T10*(1 + FUM_mit/KaT10_FUM_mit)/10;
v_T10 = Vm_T10_temp*(MAL_mit* NAD_mit)/((MAL_mit+KMT10_MAL_mittemp )*(NAD_mit+KMT10_NAD_mit_temp ) );
% T11   CIT_cyt <---> ICIT_cyt
v_T11 = Vm_T11* (CIT_cyt-ICIT_cyt/KE_T11)/(KMT11_CIT_cyt * (1 + CIT_cyt/KMT11_CIT_cyt + ICIT_cyt/KMT11_ICIT_cyt));

 % T12   ICIT_cyt + NADP<---> OG_cyt + NADPH + CO2
v_T12 = Vm_T12 * (ICIT_cyt * NADP_cyt)/((KMT12_ICIT_cyt + ICIT_cyt)*(KMT12_NADP_cyt));

% E1	NADH + 2.5*ADP + 2.5*Pi ---->NAD+ + 2.5*ATP
v_E1 = (Vm_E1 * NADH_mit * (ADP_mit^2.5) *(Pi_mit^2.5))/((NADH_mit + KME1_NADH_mit)*((ADP_mit + KME1_ADP_mit)^2.5)*((Pi_mit + KME1_Pi_mit)^2.5));

% E2	FADH----> FAD	
v_E2 = (Vm_E2 * FADH_mit * (ADP_mit^1.5)*(Pi_mit^1.5))/((FADH_mit + KME2_FADH_mit)*((ADP_mit + KME2_ADP_mit)^1.5)*((Pi_mit + KME2_Pi_mit)^1.5));

% E3    NADPH_mit + 1.5*ADP + 1.5*Pi ---> NADP + 1.5*ATP 
v_E3 =0;

% TCAT_PYR:	PYR_cyt ---> PYR_mit
KE_TCAT_PYR = 2; %assumed
v_TCAT_PYR = Vm_TCAT_PYR *(PYR_cyt - PYR_mit/KE_TCAT_PYR)/(KM_TCAT_PYR_cyt + PYR_cyt);

% TCAT_MAL:	MAL_mit + OAA_cyt---> MAL_cyt + OAA_mit
v_TCAT_MAL = Vm_TCAT_MAL * (MAL_mit*OAA_cyt - MAL_cyt*OAA_mit/KE_TCAT_OMT_mit)/((KM_TCAT_MAL_mit + MAL_mit)*(KM_TCAT_OAA_cyt + OAA_cyt));

% TCAT_OAA:	OAA_cyt ---> OAA_mit
KE_TCAT_OAA = 1; % assumed
v_TCAT_OAA = Vm_TCAT_OAA * (OAA_cyt - OAA_mit/KE_TCAT_OAA)/(KM_TCAT_OAA_cyt + OAA_cyt);

% TCAT_ATP:	ATP_mit + ADP_cyt --->ATP_cyt + ADP_mit
v_TCAT_ATP = Vm_TCAT_ATP * (1- (ATP_cyt*ADP_mit)/(ADP_cyt * ATP_mit))/((1 + 0.0203*ATP_cyt/ADP_cyt)*(1 + ADP_mit/ATP_mit)) ;

% TCAT_CIT:	CIT_mit ---> CIT_cyt
KE_TCAT_CIT = 1; %assumed
v_TCAT_CIT = Vm_TCAT_CIT * (CIT_mit - CIT_cyt/KE_TCAT_CIT)/(CIT_mit + KM_TCAT_CIT_mit);

% TCAT_OG:	OG_mit ---> OG_cyt
KE_TCAT_OG = 1;% assumed
v_TCAT_OG = Vm_TCAT_OG * (OG_mit - OG_cyt/KE_TCAT_OG)/(OG_mit + KM_TCAT_OG_mit);

%% Nitrogen assimilation
% NR:NADH  + NO3- ---> NAD + NO2- in cytosol
KE_NR_cyt = 10;
v_NR_cyt =  Vm_NR_cyt*(NO3_cyt * NADH_cyt-NO2_cyt*NAD_cyt/KE_NR_cyt)/((KM_NR_NO3_cyt + NO3_cyt)*(KM_NR_NADH_cyt + NADH_cyt));

% NiR : NO2 + FDH ---->NH4 + FD  Nitrite Reductase EC: 1.7.7.1 NiR
v_NiR_chl =  (V_NiR_chl * NO2_chl*FDH_chl)/((KM_NiR_NO2_chl +NO2_chl )*(KM_NiR_FDH_chl +FDH_chl));


% GS-GOGAT
% OG_chl + NH4_chl + ATP_chl + 2*FADH_chl ----> GLU_chl + ADP_chl + Pi_chl
% 2FAD_chl
V_gsgogate = 100;
v_gsgogate = (V_gsgogate*OG_chl*NH4_chl*FDH_chl*ATP_chl)/((KM_GOGAT_OG_chl +OG_chl )*(KM_GOGAT_FDH_chl +FDH_chl )*(KM_GS_NH4_chl +NH4_chl )*(KM_GS_ATP_chl +ATP_chl ));
v_GOGAT_chl = v_gsgogate ;
v_GS_chl = 0;% this reaction was integrated into GS-GOGAT

% DiT1: OG_cyt + MAL_chl<---->OG_chl + MAL_cyt

KE_DiT1_chl = 1;
v_DiT1_chl = V_DiT1_chl*(OG_cyt - OG_chl/KE_DiT1_chl)/(KM_DiT1_OG_cyt + (OG_cyt - OG_chl));


% DiT2: GLU_chl + MAL_cyt<---->GLU_cyt + MAL_chl 

KE_DiT2_chl = 1; %assumed
v_DiT2_chl=  V_DiT2_chl*(GLU_chl - GLU_cyt/KE_DiT2_chl)/(KM_DiT2_GLU_chl+(GLU_chl - GLU_cyt));





% NO2 and NH4 transporter on chloroplastic membrane

% NO2_cyt <---->NO2_chl
v_NO2T_chl=  (V_NO2T_chl*(NO2_cyt - NO2_chl/KE_NO2T_chl ))/(KM_NO2T_NO2_cyt + NO2_cyt );

% NH4_mit<--->NH4_cyt
v_NH4T_mit =  (V_NH4T_mit *(NH4_mit-NH4_cyt/KE_NH4T_mit ))/(KM_NH4T_NH4_mit +NH4_mit );

% NH4_cyt <---->NH4_chl
v_NH4T_chl =  (V_NH4T_chl *(NH4_cyt-NH4_chl/KE_NH4T_chl ))/(KM_NH4T_NH4_cyt +NH4_cyt );

%NO3 and NH4 transporter cellular membrane (import NO2 and NH4 into chloroplast)

KE_NO3T_cell = 0.25;
KM_NO3T_NO3_out = 20;
v_NO3T_cell =  (V_NO3T_cell *(NO3_out- NO3_cyt/KE_NO3T_cell))/(KM_NO3T_NO3_out +NO3_out );


% GPT: Glu + PYR ----> OG + ALA (EC:2.6.1.2)
v_GPT_cyt = VmGPT_cyt * (GLU_cyt*PYR_cyt - OG_cyt*ALA_cyt/KE_GPT_cyt)/ (KM_GPT_GLU_cyt * KM_GPT_PYR_cyt*(1 + GLU_cyt/KM_GPT_GLU_cyt + PYR_cyt/KM_GPT_PYR_cyt + OG_cyt/KM_GPT_OG_cyt + ALA_cyt/KM_GPT_ALA_cyt + (GLU_cyt/KM_GPT_GLU_cyt)*(PYR_cyt/KM_GPT_PYR_cyt) + (OG_cyt/KM_GPT_OG_cyt) * (ALA_cyt/KM_GPT_ALA_cyt)));

% GOT: Glu + OAA ----> OG + ASP (EC:2.6.1.1)
v_GOT_cyt = VmGOT_cyt * (GLU_cyt*OAA_cyt - OG_cyt*ASP_cyt/KE_GOT_cyt)/(KM_GOT_GLU_cyt*KM_GOT_OAA_cyt*(1 + GLU_cyt/KM_GOT_GLU_cyt + OAA_cyt/KM_GOT_OAA_cyt + OG_cyt/KM_GOT_OG_cyt + ASP_cyt/KM_GOT_ASP_cyt + (GLU_cyt/KM_GOT_GLU_cyt) * (OAA_cyt/KM_GOT_OAA_cyt) + (OG_cyt/KM_GOT_OG_cyt) * (ASP_cyt/KM_GOT_ASP_cyt)));

% NO3_cyt<--->NO3_sink
v_NO3T_sink_cyt =0;

% NH4_out <---->NH4_cyt
v_NH4T_cell =(V_NH4T_cell *(NH4_out-NH4_cyt/KE_NH4T_cell ))/(KM_NH4T_NH4_out +NH4_out );

%  NH4_cyt <---->NH4_sink
v_NH4T_sink_cyt =0;% V_NH4T_sink_cyt*NH4_cyt/(KM_NH4T_NH4_sink + NH4_cyt);

% ALA_sink_cyt
v_ALA_sink_cyt = VmALA_sink*ALA_cyt^2/(KM_ALA_sink + ALA_cyt^2);

% ASP_sink_cyt
v_ASP_sink_cyt = VmASP_sink * ASP_cyt^2/(ASP_cyt^2 + KM_ASP_sink);

% Glu_sink_cyt
KM_GLU_sink = 300;
v_GLU_sink_cyt = VmGLU_sink*GLU_cyt^2/(KM_GLU_sink + GLU_cyt^2);
v_GLN_sink_chl = 0;

% NO2_sink_cyt
v_NO2_sink_cyt =0;

% OAA_cyt ----> sink
v_OAA_to_sink_cyt =0;

% MAL_cyt ---> sink
v_MAL_to_sink_cyt = Vm_MAL_to_sink_cyt*MAL_cyt^2/(KMg_MAL_to_sink_cyt + MAL_cyt^2);

% PYR_cyt ---> sink  Please pay attention to the factor that, Pyruvate is a importent substrat of nitrogen assimilation.
% So, the consumption of PYR should be changed in the future.
v_PYR_to_sink_cyt = Vm_PYR_to_sink_cyt*PYR_cyt/(KMg_PYR_to_sink_cyt + PYR_cyt);


v_CIT_sink_cyt  =0;% Vm_CIT_sink_cyt * CIT_cyt/(CIT_cyt + KM_CIT_sink_cyt);

% TCA_OG_sink   OG_cyt <---> OG_sink
v_OG_sink_cyt =0;

% the following reactions are assumed for Glycine and Serine pool-sink,
v_GLY_cyt_sink = Vm_Gly_cyt_sink*GLY_cyt^2/(GLY_cyt^2 + Km_Gly_cyt_sink);

% SER_cyt ---> Ser_cyt_sink
v_SER_cyt_sink = Vm_Ser_cyt_sink*SER_cyt^2/(SER_cyt^2 + Km_Ser_cyt_sink);

% G84:ATP ---> ADP + Pi  on the vacuole membrance
v_g84_cyt = Vmg84_cyt*ATP_cyt/(KMg84_ATP_cyt + ATP_cyt);

% NADH_consumption NADH ----> NAD + H
KM_NADH_comsumption_cyt = 0.008; % assumed
Vm_NADH_comsumption_cyt =32; % assumed
v_NADH_comsumption_cyt = Vm_NADH_comsumption_cyt*NADH_cyt^2/(KM_NADH_comsumption_cyt + NADH_cyt^2);


%NADH-hydrolysis NADH_cyt + 1.5ADP_cyt + 1.5Pi_cyt ---> NAD + 1.5ATP
v_NADs_cyt	= (Vm_NADs_cyt*NADH_cyt * (ADP_cyt^1.5) * (Pi_cyt^1.5))/((KM_NADs_NADH_cyt + NADH_cyt)*((KM_NADs_ADP_cyt + ADP_cyt)^1.5)*((KM_NADs_Pi_cyt + Pi_cyt)^1.5));


% NADPH hydrolysis
v_NADPs_cyt = (Vm_NADPs_cyt*NADPH_cyt * (ADP_cyt^1.5) * (Pi_cyt^1.5))/((KM_NADPs_NADPH_cyt + NADPH_cyt)*((KM_NADPs_ADP_cyt + ADP_cyt)^1.5)*((KM_NADPs_Pi_cyt + Pi_cyt)^1.5));

% GOA_per <----> GOA_sink
v_GOA_cyt_sink =0;

  



%%
% Pi_chl
Vol_chl = 30;
Vol_cyt = 30;
Vol_mit = 4.1;

%% PS-Starch

Enzyme = zeros(23,1);

v_CIT_from_sink = 1*(0.2 - CIT_cyt/1)/(CIT_cyt + 0.1);
%% % PS-PR-Starch-PGA-GT-N
if pathway == 5   % Means all the pathway have been considered
 %	RuBP_chl
Enzyme(1)	 = (	v13-v1-v111	)/Vol_chl	;
%	PGA_chl
Enzyme(2)	 = (	2*v1 - v2 - v32 + v113 + v111 -v_gchl1	)/Vol_chl	;
%	DPGA_chl
Enzyme(3)	 = (	v2 - v3	)/Vol_chl	;
%	GAP_chl 
Enzyme(4)	 = (	v3 - v4 - v10 - v5 - v7 - v33	)/Vol_chl	;
%	DHAP_chl 
Enzyme(5)	 = (	v4 - v5 - v8 - v31	)/Vol_chl	;
%	FBP_chl
Enzyme(6)	 = (	v5-v6	)/Vol_chl	;
%	E4P_chl	
Enzyme(7)	 = (	v7-v8	)/Vol_chl	;
%	S7P_chl	
Enzyme(8)	 = (	v9-v10	)/Vol_chl	;
%	SBP_chl
Enzyme(9)	 = (	v8 - v9	)/Vol_chl	;
%	F6P_chl	
Enzyme(10)	 = (	v6 - v7 - v_starch1	)/Vol_chl	;
%	G6P_chl
Enzyme(11)	 = (	v_starch1 - v_starch2 	)/Vol_chl	;
%	G1P_chl	
Enzyme(12)	 = (	v_starch2 - v23 + v25 - v_g15_cyt 	)/Vol_chl	;
%	Xu5P_chl
Enzyme(13)	 = (	v7 + v10 - v12	)/Vol_chl	;
%	Ru5P_chl
Enzyme(14)	 = (	v11 + v12 - v13	)/Vol_chl	;
%	Ri5P_chl
Enzyme(15)	 = (	v10- v11	)/Vol_chl	;
%	ADPG_chl
Enzyme(16)	 = (	v23 - v24	)/Vol_chl	;
%	Starch
Enzyme(17)	 = 	( v24 - v25	)/Vol_chl	;
% Enzyme(17)	 = 0;%(	v24 - v26 - v27 - v25	)/Vol_chl	;
%	Maltose_chl	
Enzyme(18)	 = (	0	)/Vol_chl	;
%	GLUCOSE_chl	
Enzyme(19)	 = 0;%(	v26 - v_GLUCOSE_ex_chl	)/Vol_chl	;
%	ATP_chl
% Enzyme(20)	 = (	v16 - v2 - v23 - v13 - v113  - v_GS_chl )/Vol_chl	;
Enzyme(20)	 = (	v16 - v2 - v23 - v13 - v113  - v_gsgogate )/Vol_chl	;
%	NADPH_chl
Enzyme(21)	 = (	v18 - v3 - v_gchl4	)/Vol_chl	;
%	CO2_chl
Enzyme(22)	 = (	0	)/Vol_chl	;
%	O2_chl
Enzyme(23)	 = (	0	)/Vol_chl	;
%	GCEA_chl
Enzyme(24)	 = (	v1in  - v113	)/Vol_chl	;
%	GCA_chl 
Enzyme(25)	 = (	v112 - v2out	)/Vol_chl	;
%	PGCA_chl 
Enzyme(26)	 = (	v111 - v112	)/Vol_chl	;
%	GCA_cyt
Enzyme(27)	 = (	v2out - v121	)/Vol_cyt	;
%	GOA_cyt
Enzyme(28)	 = (	v121 - v122- v124 - vf1	- v_GOA_cyt_sink)/Vol_cyt	;
%	SER_cyt	
Enzyme(29)	 = (	v_SerT_mit - v122 - v_SER_cyt_sink	)/Vol_cyt	;
%	GLY_cyt	
Enzyme(30)	 = (	v122 + v124 - v_GlyT_mit - v_GLY_cyt_sink	)/Vol_cyt	;
%	HPR_cyt
Enzyme(31)	 = (	v122 - v123	)/Vol_cyt	;
%	GCEA_cyt
Enzyme(32)	 = (	v123 - v1in	)/Vol_cyt	;
%	P2GA_chl
Enzyme(33)	 = (	v_gchl1-v_gchl2	)/Vol_chl	;
%	PEP_chl
Enzyme(34)	 = (	v_gchl2-v_gchl3-v_gchl_PEP_sink-v_PPT_chl	)/Vol_chl	;
%	OAA_chl
Enzyme(35)	 = (	v_gchl3+v_OMT_chl-v_gchl4	)/Vol_chl	;
%	MAL_chl
Enzyme(36)	 = (	v_gchl4-v_OMT_chl-v_gchl_MAL_sink	)/Vol_chl	;
%	HCO3_chl
Enzyme(37)	 = (	0	)/Vol_chl	;
%	SUC_cyt
Enzyme(38)	 = (	v_57_cyt - v_g13_cyt - v_62_cyt - v_g10_cyt	)/Vol_cyt	;
%	SUCP_cyt
Enzyme(39)	 = (	v_56_cyt - v_57_cyt	)/Vol_cyt	;
%	UDPG_cyt
Enzyme(40)	 = (	v_55_cyt + v_g13_cyt - v_56_cyt	)/Vol_cyt	;
%	UTP_cyt
Enzyme(41)	 = (	v_60_cyt - v_55_cyt	)/Vol_cyt	;
%	Maltose_cyt
Enzyme(42)	 = (	0	)/Vol_cyt	;
%	H6P_cyt
Enzyme(43)	 = (	v_g112_cyt + v_g111_cyt - v_55_cyt - v_59_cyt + v_58_cyt - v_g91_cyt + v_52_cyt - v_g92_cyt - v_56_cyt + v_g15_cyt	)/Vol_cyt	;
%	FBP_cyt
Enzyme(44)	 = (	v_51_cyt - v_52_cyt + v_g91_cyt + v_g92_cyt	)/Vol_cyt	;
%	F26BP_cyt
Enzyme(45)	 = (	v_59_cyt - v_58_cyt	)/Vol_cyt	;
%	GAP_cyt
Enzyme(46)	 = (	v33 + v_g3_cyt  - v_51_cyt - v_g5_cyt - v_g41_cyt	)/Vol_cyt	;
%	DHAP_cyt
Enzyme(47)	 = (	v31 - v_g3_cyt - v_51_cyt	)/Vol_cyt	;
%	DPGA_cyt
Enzyme(48)	 = (	v_g41_cyt - v_g42_cyt	)/Vol_cyt	;
%	PGA_cyt
Enzyme(49)	 = (	v32 + v_g42_cyt  +  v_g5_cyt - v_g6_cyt	)/Vol_cyt	;
%	P2GA_cyt
Enzyme(50)	 = (	v_g6_cyt - v_g7_cyt	)/Vol_cyt	;
%	PEP_cyt
Enzyme(51)	 = (	v_g7_cyt - v_g821_cyt - v_g81_cyt	+ v_PPDK_cyt	)/Vol_cyt	;
%	OAA_cyt
Enzyme(52)	 = (	v_g821_cyt  - v_g822_cyt  - v_OMT_chl - v_TCAT_OAA - v_TCAT_MAL - v_GOT_cyt - v_OAA_to_sink_cyt	)/Vol_cyt	;
%	MAL_cyt
Enzyme(53)	 = (	v_g822_cyt  + v_OMT_chl + v_TCAT_MAL  - v_MAL_to_sink_cyt 	)/Vol_cyt	;
%	PYR_cyt
Enzyme(54)	 = (	v_g81_cyt  - v_PPDK_cyt - v_TCAT_PYR - v_GPT_cyt - v_PYR_to_sink_cyt	)/Vol_cyt	;
%	FRU_cyt
Enzyme(55)	 = (	v_g10_cyt + v_g13_cyt - v_g111_cyt	)/Vol_cyt	;
%	GLUCOSE_cyt
Enzyme(56)	 = (	v_GLUCOSE_ex_chl - v_g112_cyt + v_g10_cyt	)/Vol_cyt	;
%	NAD_cyt
Enzyme(57)	 = (	v_g822_cyt + v_NADs_cyt + v_NR_cyt - v_g41_cyt + v123 + v_NADH_comsumption_cyt	)/Vol_cyt	;
%	NADP_cyt
Enzyme(58)	 = (	v_NADPs_cyt - v_g5_cyt - v_T12	)/Vol_cyt	;
%	ADP_cyt	
Enzyme(59)	 = (	v_g111_cyt + v_g112_cyt + v_60_cyt + v_59_cyt + v_g92_cyt + v_g84_cyt  - v_g81_cyt - v_g42_cyt  -1.5*v_NADPs_cyt - 1.5*v_NADs_cyt + 2*v_PPDK_cyt - v_TCAT_ATP	)/Vol_cyt	;
%	NO3_cyt
Enzyme(60)	 = (	v_NO3T_cell - v_NR_cyt - v_NO3T_sink_cyt	)/Vol_cyt	;
%	PPi_cyt
Enzyme(61)	 = (	v_55_cyt - v_61_cyt - v_g91_cyt + v_PPDK_cyt	)/Vol_cyt	;
%	Test4
Enzyme(62)	 = 0	;
%	Test5
Enzyme(63)	 = 0	;
%	Test1
Enzyme(64)	 = 0		;
%	Test2
Enzyme(65)	 = 0		;
%	Test3
Enzyme(66)	 = 0		;




%	Pyr_mit
Enzyme(67)	 = (	v_TCAT_PYR + v_T10 - v_T1	)/Vol_mit	;
%	AcCoA_mit
Enzyme(68)	 = (	v_T1 - v_T2	)/Vol_mit	;
%	OAA_mit
Enzyme(69)	 = (	v_T9 - v_T2 + v_TCAT_OAA + v_TCAT_MAL	)/Vol_mit	;
%	CIT_mit
Enzyme(70)	 = (	v_T2 - v_T3 - v_TCAT_CIT	)/Vol_mit	;
%	ICIT_mit
Enzyme(71)	 = (	v_T3 - v_T4_NAD	)/Vol_mit	;
%	OG_mit
Enzyme(72)	 = (	v_T4_NAD  - v_T5 - v_TCAT_OG	)/Vol_mit	;
%	SuccCoA_mit
Enzyme(73)	 = (	v_T5 - v_T6	)/Vol_mit	;
%	Succ_mit
Enzyme(74)	 = (	v_T6 - v_T7	)/Vol_mit	;
%	FADH_mit
Enzyme(75)	 = (	v_T7 - v_E2	)/Vol_mit	;
%	FUM_mit
Enzyme(76)	 = (	v_T7 - v_T8	)/Vol_mit	;
%	MAL_mit
Enzyme(77)	 = (	v_T8 - v_T9 - v_T10 - v_TCAT_MAL  )/Vol_mit	;
%	Pi_mit
% Enzyme(78)	 = (	v_TCAT_ATP - v_T6 - 2.5*v_E1 - 1.5*v_E2 	)/Vol_mit	;
Enzyme(78)	 = (	v_TCAT_ATP - v_T6 - 2.5*v_E1 - 1.5*v_E2 + vf2 	)/Vol_mit	;
%	ATP_mit
% Enzyme(79)	 = (	v_T6 + 2.5*v_E1 + 1.5*v_E2 - v_TCAT_ATP	)/Vol_mit	;
Enzyme(79)	 = (	v_T6 + 2.5*v_E1 + 1.5*v_E2 - v_TCAT_ATP - vf2	)/Vol_mit	;
%	NADPH_mit
Enzyme(80)	 = (	0	)/Vol_mit	;
%	NADH_mit
% Enzyme(81)	 = (	v_T4_NAD + v_T1 + v_T5 + v_T9 + v_T10 - v_E1 + v131	)/Vol_mit	;
Enzyme(81)	 = (	v_T4_NAD + v_T1 + v_T5 + v_T9 + v_T10 - v_E1 + v131 - vf4	)/Vol_mit	;
%	CO2_mit
Enzyme(82)	 = (	0	)/Vol_mit	;
%	OG_cyt
Enzyme(83)	 = (	v_T12 + v_TCAT_OG + v124 + (v_GPT_cyt + v_GOT_cyt)  - v_OG_sink_cyt- v_DiT1_chl 	)/Vol_cyt	;
%	CIT_cyt
% Enzyme(84)	 = (	v_TCAT_CIT - v_CIT_sink_cyt - v_T11	)/Vol_cyt	;
Enzyme(84)	 = (	v_CIT_from_sink +  v_TCAT_CIT - v_CIT_sink_cyt - v_T11	)/Vol_cyt	;
%	ICIT_cyt
Enzyme(85)	 = (	v_T11 - v_T12	)/Vol_cyt	;
%	GLY_mit
% Enzyme(86)	 = (	v_GlyT_mit - 2*v131	)/Vol_mit	;
Enzyme(86)	 = (	v_GlyT_mit - v131 - v132	)/Vol_mit	;
%	SER_mit
% Enzyme(87)	 = (	v131 - v_SerT_mit	)/Vol_mit	;
Enzyme(87)	 = (	v132 - v_SerT_mit	)/Vol_mit	;
%	NH4_mit
Enzyme(88)	 = (	v131 - v_NH4T_mit	)/Vol_mit	;
%	GLU_cyt	
Enzyme(89)	 = (	v_DiT2_chl - v_GLU_sink_cyt - v124 - v_GOT_cyt - v_GPT_cyt	)/Vol_cyt	;
%	GLU_chl
% Enzyme(90)	 = (	2*v_GOGAT_chl - v_GS_chl - v_DiT2_chl	)/Vol_chl	;
Enzyme(90)	 = (	v_gsgogate - v_DiT2_chl	)/Vol_chl	;
%	ASP_chl
Enzyme(91)	 = (	0	)/Vol_chl	;
%	ASP_cyt
Enzyme(92)	 = (	v_GOT_cyt - v_ASP_sink_cyt	)/Vol_cyt	;
%	NO2_chl
Enzyme(93)	 = (	v_NO2T_chl - v_NiR_chl	)/Vol_chl	;
%	NH4_chl
% Enzyme(94)	 = (	v_NH4T_chl + v_NiR_chl - v_GS_chl	)/Vol_chl	;
Enzyme(94)	 = (	v_NH4T_chl + v_NiR_chl - v_gsgogate	)/Vol_chl	;
%	GLN_chl
% Enzyme(95)	 = (	v_GS_chl - v_GOGAT_chl   )/Vol_chl	;
Enzyme(95)	 =0;% (	v_GS_chl - v_GOGAT_chl	- v_GLN_sink_chl    )/Vol_chl	;
%	FDH_chl
% Enzyme(96)	 = (	v17 - 6*v_NiR_chl	- 2*v_GOGAT_chl - 2*v18)/Vol_chl	;
Enzyme(96)	 = (	v17 - 6*v_NiR_chl	- 2*v_gsgogate - 2*v18)/Vol_chl	;
%	OG_chl	
% Enzyme(97)	 = (	v_DiT1_chl - v_GOGAT_chl	)/Vol_chl	;
Enzyme(97)	 = (	v_DiT1_chl - v_gsgogate	)/Vol_chl	;
%	ALA_cyt	
Enzyme(98)	 = (	v_GPT_cyt - v_ALA_sink_cyt	)/Vol_cyt	;
%	Test6	
Enzyme(99)	 = (	0	)/Vol_cyt	;
%	NO2_cyt	
Enzyme(100)	 = (	v_NR_cyt - v_NO2T_chl	- v_NO2_sink_cyt)/Vol_cyt	;
%	NH4_cyt
Enzyme(101)	 = (	v_NH4T_cell + v_NH4T_mit - v_NH4T_chl  - v_NH4T_sink_cyt	)/Vol_cyt	;
%	H2O2_per	
Enzyme(102)	 = (	0	)/Vol_cyt	;
%	CO2_cyt	
Enzyme(103)	 = (	0	)/Vol_cyt	;
%	FOA_per	
Enzyme(104)	 = (	vf1-vT_FOA	)/Vol_cyt	;
%	FOA_mit	
Enzyme(105)	 = (	vT_FOA - vf2	)/Vol_mit	;
%	mtlTHF_mit	
Enzyme(106)	 = (	v131 + vf4 - v132	)/Vol_mit	;
%	forTHF_mit	
Enzyme(107)	 = (	vf2 - vf3	)/Vol_mit	;
%	mtnTHF_mit	
Enzyme(108)	 = (	vf3-vf4	)/Vol_mit	;
%	NO3_out	
Enzyme(109)	 = 0;%(	vf2 - vf3	)/Vol_mit	;
%	NH4_out	
Enzyme(110)	 = 0;%(	vf3-vf4	)/Vol_mit	;
%   Jmax
Enzyme(111) = 0; %Jmax
    
   
end




%%
Vol_cell = Vol_chl + Vol_cyt + Vol_mit;
Total_Photo_rate = v1;
Photo_respiration_rate = v131;
Dark_respiration_rate = v_T1 + v_T4_NAD + v_T5 + v_T10 + v_T12;
Net_Photo_rate = v1 - (v131 - vf1) -(v_T1 + v_T4_NAD + v_T5 + v_T10 + v_T12)  + v_g821_cyt + v_gchl3;
alpha_gly = v_GLY_cyt_sink/v121;
alpha_ser = 3*v_SER_cyt_sink/(2*v121);
Nitrogen_assimilation_rate = 2*v_GLN_sink_chl + v_GLU_sink_cyt + v_ALA_sink_cyt + v_ASP_sink_cyt + v_GLY_cyt_sink + v_SER_cyt_sink; % Nitrogen assimlation rate


global VEL;
if (TIME_N ==0)
    TIME_N = 1;
end

if (t > OLD_TIME)
    TIME_N = TIME_N + 1;
    OLD_TIME = t;
end
VEL(TIME_N,1)	 =	t	;
VEL(TIME_N,2)	 =	v1	;
VEL(TIME_N,3)	 =	v2	;
VEL(TIME_N,4)	 =	v3	;
VEL(TIME_N,5)	 =	v4	;
VEL(TIME_N,6)	 =	v5	;
VEL(TIME_N,7)	 =	v6	;
VEL(TIME_N,8)	 =	v7	;
VEL(TIME_N,9)	 =	v8	;
VEL(TIME_N,10)	 =	v9	;
VEL(TIME_N,11)	 =	v10	;
VEL(TIME_N,12)	 =	v11	;
VEL(TIME_N,13)	 =	v12	;
VEL(TIME_N,14)	 =	v13	;
VEL(TIME_N,15)	 =	v16	;
VEL(TIME_N,16)	 =	v17	;
VEL(TIME_N,17)	 =	v18	;
VEL(TIME_N,18)	 =	v23	;
VEL(TIME_N,19)	 =	v24	;
VEL(TIME_N,20)	 =	v25	;
VEL(TIME_N,21)	 =	v26	;
VEL(TIME_N,22)	 =	v27	;
VEL(TIME_N,23)	 =	v_GLUCOSE_ex_chl	;
VEL(TIME_N,24)	 =	v_starch1	;
VEL(TIME_N,25)	 =	v_starch2	;
VEL(TIME_N,26)	 =	v31	;
VEL(TIME_N,27)	 =	v32	;
VEL(TIME_N,28)	 =	v33	;
VEL(TIME_N,29)	 =	v111	;
VEL(TIME_N,30)	 =	v112	;
VEL(TIME_N,31)	 =	v113	;
VEL(TIME_N,32)	 =	v121	;
VEL(TIME_N,33)	 =	v122	;
VEL(TIME_N,34)	 =	v123	;
VEL(TIME_N,35)	 =	v124	;
VEL(TIME_N,36)	 =	v131	;
VEL(TIME_N,37)	 =	v2out	;
VEL(TIME_N,38)	 =	v1in	;
VEL(TIME_N,39)	 =	v_GLY_cyt_sink	;
VEL(TIME_N,40)	 =	v_SER_cyt_sink	;
VEL(TIME_N,41)	 =	v_gchl1	;
VEL(TIME_N,42)	 =	v_gchl2	;
VEL(TIME_N,43)	 =	v_gchl3	;
VEL(TIME_N,44)	 =	v_gchl4	;
VEL(TIME_N,45)	 =	v_gchl5	;
VEL(TIME_N,46)	 =	v_PPT_chl	;
VEL(TIME_N,47)	 =	v_gchl_PEP_sink	;
VEL(TIME_N,48)	 =	v_gchl_MAL_sink	;
VEL(TIME_N,49)	 =	v_OMT_chl	;
VEL(TIME_N,50)	 =	v_GlyT_mit	;
VEL(TIME_N,51)	 =	v_SerT_mit	;
VEL(TIME_N,52)	 =	v_51_cyt	;
VEL(TIME_N,53)	 =	v_52_cyt	;
VEL(TIME_N,54)	 =	v_55_cyt	;
VEL(TIME_N,55)	 =	v_56_cyt	;
VEL(TIME_N,56)	 =	v_57_cyt	;
VEL(TIME_N,57)	 =	v_58_cyt	;
VEL(TIME_N,58)	 =	v_59_cyt	;
VEL(TIME_N,59)	 =	v_60_cyt	;
VEL(TIME_N,60)	 =	v_61_cyt	;
VEL(TIME_N,61)	 =	v_62_cyt	;
VEL(TIME_N,62)	 =	v_g91_cyt	;
VEL(TIME_N,63)	 =	v_g92_cyt	;
VEL(TIME_N,64)	 =	v_g10_cyt	;
VEL(TIME_N,65)	 =	v_g111_cyt	;
VEL(TIME_N,66)	 =	v_g112_cyt	;
VEL(TIME_N,67)	 =	v_g13_cyt	;
VEL(TIME_N,68)	 =	v_g41_cyt	;
VEL(TIME_N,69)	 =	v_g42_cyt	;
VEL(TIME_N,70)	 =	v_g5_cyt	;
VEL(TIME_N,71)	 =	v_g6_cyt	;
VEL(TIME_N,72)	 =	v_g7_cyt	;
VEL(TIME_N,73)	 =	v_g81_cyt	;
VEL(TIME_N,74)	 =	v_g821_cyt	;
VEL(TIME_N,75)	 =	v_g822_cyt	;
VEL(TIME_N,76)	 =	0	;
VEL(TIME_N,77)	 =	v_g84_cyt	;
VEL(TIME_N,78)	 =	v_NADs_cyt	;
VEL(TIME_N,79)	 =	v_NADPs_cyt	;
VEL(TIME_N,80)	 =	v_Na1_cyt	;
VEL(TIME_N,81)	 =	v_PPDK_cyt	;
VEL(TIME_N,82)	 =	v_OAA_to_sink_cyt	;
VEL(TIME_N,83)	 =	v_MAL_to_sink_cyt	;
VEL(TIME_N,84)	 =	v_T1	;
VEL(TIME_N,85)	 =	v_T2	;
VEL(TIME_N,86)	 =	v_T3	;
VEL(TIME_N,87)	 =	v_T4_NAD	;
VEL(TIME_N,88)	 =	v_T4_NADP	;
VEL(TIME_N,89)	 =	v_T5	;
VEL(TIME_N,90)	 =	v_T6	;
VEL(TIME_N,91)	 =	v_T7	;
VEL(TIME_N,92)	 =	v_T8	;
VEL(TIME_N,93)	 =	v_T9	;
VEL(TIME_N,94)	 =	v_T10	;
VEL(TIME_N,95)	 =	v_T11	;
VEL(TIME_N,96)	 =	v_T12	;
VEL(TIME_N,97)	 =	v_E1	;
VEL(TIME_N,98)	 =	v_E2	;
VEL(TIME_N,99)	 =	v_E3	;
VEL(TIME_N,100)	 =	v_CIT_sink_cyt	;
VEL(TIME_N,101)	 =	v_OG_sink_cyt	;
VEL(TIME_N,102)	 =	v_TCAT_PYR	;
VEL(TIME_N,103)	 =	v_TCAT_MAL	;
VEL(TIME_N,104)	 =	v_TCAT_OAA	;
VEL(TIME_N,105)	 =	v_TCAT_ATP	;
VEL(TIME_N,106)	 =	v_TCAT_CIT	;
VEL(TIME_N,107)	 =	v_TCAT_OG	;
VEL(TIME_N,108)	 =	v_PYR_to_sink_cyt	;
VEL(TIME_N,109)	 =	v_GlyT_mit	;
VEL(TIME_N,110)	 =	v_SerT_mit	;
VEL(TIME_N,111)	 = 	v_NR_cyt	;
VEL(TIME_N,112)	 = 	v_NiR_chl	;
VEL(TIME_N,113)	 = 	v_GS_chl	;
VEL(TIME_N,114)	 = 	v_GOGAT_chl	;
VEL(TIME_N,115)	 = 	v_DiT1_chl	;
VEL(TIME_N,116)	 = 	v_DiT2_chl	;
VEL(TIME_N,117)	 = 	v_NO2T_chl	;
VEL(TIME_N,118)	 = 	v_NH4T_chl	;
VEL(TIME_N,119)	 = 	v_NO3T_cell	;
VEL(TIME_N,120)	 = 	v_NH4T_cell	;
VEL(TIME_N,121)	 = 	v_GPT_cyt	;
VEL(TIME_N,122)	 = 	v_GOT_cyt	;
VEL(TIME_N,123)	 = 	v_GLU_sink_cyt	;
VEL(TIME_N,124)	 = 	v_ALA_sink_cyt	;
VEL(TIME_N,125)	 = 	v_ASP_sink_cyt	;
VEL(TIME_N,126)	 = 	v_NH4T_mit	;
VEL(TIME_N,127)	 = v_NH4T_sink_cyt	;
VEL(TIME_N,128)	 = v_GLN_sink_chl	;
VEL(TIME_N,129)	 = v_NO2_sink_cyt	;
VEL(TIME_N,130)	 = v_NO2_sink_cyt	;	
VEL(TIME_N,131)	 = 	v132	;
VEL(TIME_N,132)	 = 	vf1	;
VEL(TIME_N,133)	 = 	vT_FOA	;
VEL(TIME_N,134)	 = 	vf2	;
VEL(TIME_N,135)	 = 	vf3	;
VEL(TIME_N,136)	 = 	vf4	;
VEL(TIME_N,137)	 = 	v_GOA_cyt_sink	;
VEL(TIME_N,138)  =  v_NO3T_sink_cyt;
VEL(TIME_N,139)  =  v_NADH_comsumption_cyt  ;
VEL(TIME_N,140)  =  v_CIT_from_sink  ;




global constant_flux;
constant_flux(TIME_N,1) = t;
constant_flux(TIME_N,2) = v32;
constant_flux(TIME_N,3) = v31 + v33;
constant_flux(TIME_N,4) = 2*v_GLN_sink_chl + v_GLU_sink_cyt + v_ALA_sink_cyt + v_ASP_sink_cyt + v_GLY_cyt_sink + v_SER_cyt_sink; % Nitrogen assimlation rate
constant_flux(TIME_N,5) = v_T4_NAD + v_T12 + v_T5; % TCA cycle flux
constant_flux(TIME_N,6) = v_T1; % PDC flux
constant_flux(TIME_N,7) = v_g7_cyt	; % Glycolysis flux
constant_flux(TIME_N,8) = v_GLY_cyt_sink + v_SER_cyt_sink	; % NA_photorespiration


global Net_Photo_rate_last
Net_Photo_rate_last = Net_Photo_rate;

% 
global Gas_exchange_rate;
Gas_exchange_rate(TIME_N,1) =t;
Gas_exchange_rate(TIME_N,2) =Total_Photo_rate;
Gas_exchange_rate(TIME_N,3) =Photo_respiration_rate;
Gas_exchange_rate(TIME_N,4) =Dark_respiration_rate;
Gas_exchange_rate(TIME_N,5) =Net_Photo_rate;



end


