function  [Sub,K,Vmax] = C3_CN_Ini(CO2_chl_Cc,O2_chl_input,Light)

%% 


% metabolites in calvin cycle
RUBP_chl	 = 	2	;
PGA_chl	 = 	2.4	;
DPGA_chl	 = 	0.0011	;
GAP_chl              	 = 	0.25	;
DHAP_chl    	 = 	4.75	;
FBP_chl	 = 	0.67	;
E4P_chl	 = 	0.05	;
S7P_chl	 = 	2	;
SBP_chl	 = 	0.3	;
F6P_chl	 = 	0.73	;
G6P_chl	 = 	0.94	;
G1P_chl	 = 	0.4	;
Xu5P_chl	 = 	0.1	;
Ru5P_chl	 = 	0.05	;
Ri5P_chl	 = 	0.06	;
ADPG_chl	 = 	0.005	;
Starch_chl	 = 	1	;
Maltose_chl	 = 	1	;
GLUCOSE_chl	 = 	1	;
ATP_chl	 = 	0.68	;
NADPH_chl	 = 	0.42	;
CO2_chl	 = 	CO2_chl_Cc	;
O2_chl	 = 	O2_chl_input	;
GCEA_chl	 = 	0.1814	;
GCA_chl 	 = 	0.36	;
PGCA_chl 	 = 	0.0029	;
GCA_cyt	 = 	0.36	;
GOA_cyt	 = 	0.028	;
SER_cyt	 = 	7.5/2	;
GLY_cyt	 = 	1.8	;
HPR_cyt	 = 	0.0035	;
GCEA_cyt	 = 	0.1812	;
P2GA_chl	 = 	0.1	;
PEP_chl	 = 	0.1	;

HCO3_chl	 = 	0.077	;

SUC_cyt	 = 	1	;		
SUCP_cyt	 = 	1	;		
UDPG_cyt	 = 	0.17	;		
UTP_cyt	 = 	0.5	;		
Maltose_cyt	 = 	1	;	%mM	Assumed
H6P_cyt	 = 	4	;		
FBP_cyt	 = 	0.2	;		
F26BP_cyt	 = 	7.8*10^(-3)	;		
GAP_cyt	 = 	0.5/2	;		
DHAP_cyt	 = 	2*2	;		
DPGA_cyt	 = 	0.1	;		
PGA_cyt	 = 	0.5*4	;		
P2GA_cyt	 = 	0.5	;		
PEP_cyt	 = 	0.1	;		
OAA_cyt	 = 	0.098	;		
MAL_cyt	 = 	1	;		
PYR_cyt	 = 	0.1	;		
FRU_cyt	 = 	1	;		
GLUCOSE_cyt	 = 	1	;		
NAD_cyt	 = 	0.8	;		
NADP_cyt	 = 	0.15	;		
ADP_cyt	 = 	0.5	;		
NO3_cyt	 = 	5	;		
PPi_cyt	 = 	0.01	;		
MAL_chl	 = 	3	;		
OAA_chl	 = 	0.003	;	
	
Test1	 = 	1	;		
Test2	 = 	1	;		
Test3	 = 	1	;	
Test4	 = 	1	;		
Test5	 = 	1	;

PYR_mit	 = 	0.51	;		
AcCoA_mit	 = 	0.15	;		
OAA_mit	 = 	0.007	;		
CIT_mit	 = 	1	;		
ICIT_mit	 = 	0.05	;		
OG_mit	 = 	0.5	;		
SuccCoA_mit	 = 	0.1	;		
SUCC_mit	 = 	0.5	;		
FADH_mit	 = 	0.2	;		
FUM_mit	 = 	0.1	;		
MAL_mit	 = 	3	;		
Pi_mit	 = 	3.5	;		
ATP_mit	 = 	2	;		
NADPH_mit	 = 	0.05	;		
NADH_mit	 = 	0.455	;		
CO2_mit	 = 	0.012	;		
OG_cyt	 = 	0.2	;		
CIT_cyt	 = 	0.2	;		
ICIT_cyt	 = 	0.03	;		
GLY_mit	 = 	0.9	;		
SER_mit	 = 	6	;		
NH4_mit	 = 	0.02	;	

GLU_cyt	 = 	24	;
GLU_chl  =  30 ;
ASP_chl  =  1 ;
ASP_cyt  =  1 ;

NO2_chl	 = 	0.5	;
NH4_chl	 = 	0.02/2	;
GLN_chl	 = 	4.8	;
FDH_chl	 = 	0.03	;
OG_chl	 = 	0.007	;
ALA_cyt	 = 	3.4	;
test6 = 1;

NO2_cyt	 = 	2	;
NH4_cyt	 = 	0.03	;

H2O2_per	 = 0.014		;
CO2_cyt	 = 	0.012	;
FOA_per	 = 	0.02	;
FOA_mit	 = 	0.018	;
mtlTHF_mit	 = 	0.2	;
forTHF_mit	 = 	0.1	 ;
mtnTHF_mit	 = 	0.1	;

NO3_out  = 25  ;
NH4_out  = 0.04*50  ;
Jmax  =  400*1.5  ;

Sub(1)	  =  	RUBP_chl	;
Sub(2)	  =  	PGA_chl	;
Sub(3)	  =  	DPGA_chl	;
Sub(4)	  =  	GAP_chl              	;
Sub(5)	  =  	DHAP_chl    	;
Sub(6)	  =  	FBP_chl	;
Sub(7)	  =  	E4P_chl	;
Sub(8)	  =  	S7P_chl	;
Sub(9)	  =  	SBP_chl	;
Sub(10)	  =  	F6P_chl	;
Sub(11)	  =  	G6P_chl	;
Sub(12)	  =  	G1P_chl	;
Sub(13)	  =  	Xu5P_chl	;
Sub(14)	  =  	Ru5P_chl	;
Sub(15)	  =  	Ri5P_chl	;
Sub(16)	  =  	ADPG_chl	;
Sub(17)	  =  	Starch_chl	;
Sub(18)	  =  	Maltose_chl	;
Sub(19)	  =  	GLUCOSE_chl	;
Sub(20)	  =  	ATP_chl	;
Sub(21)	  =  	NADPH_chl	;
Sub(22)	  =  	CO2_chl	;
Sub(23)	  =  	O2_chl	;
Sub(24)	  =  	GCEA_chl	;
Sub(25)	  =  	GCA_chl 	;
Sub(26)	  =  	PGCA_chl 	;
Sub(27)	  =  	GCA_cyt	;
Sub(28)	  =  	GOA_cyt	;
Sub(29)	  =  	SER_cyt	;
Sub(30)	  =  	GLY_cyt	;
Sub(31)	  =  	HPR_cyt	;
Sub(32)	  =  	GCEA_cyt	;
Sub(33)	  =  	P2GA_chl	;
Sub(34)	  =  	PEP_chl	;
Sub(35)	  =  	OAA_chl	;
Sub(36)	  =  	MAL_chl	;
Sub(37)	  =  	HCO3_chl	;
Sub(38)	  =  	SUC_cyt	;
Sub(39)	  =  	SUCP_cyt	;
Sub(40)	  =  	UDPG_cyt	;
Sub(41)	  =  	UTP_cyt	;
Sub(42)	  =  	Maltose_cyt	;
Sub(43)	  =  	H6P_cyt	;
Sub(44)	  =  	FBP_cyt	;
Sub(45)	  =  	F26BP_cyt	;
Sub(46)	  =  	GAP_cyt	;
Sub(47)	  =  	DHAP_cyt	;
Sub(48)	  =  	DPGA_cyt	;
Sub(49)	  =  	PGA_cyt	;
Sub(50)	  =  	P2GA_cyt	;
Sub(51)	  =  	PEP_cyt	;
Sub(52)	  =  	OAA_cyt	;
Sub(53)	  =  	MAL_cyt	;
Sub(54)	  =  	PYR_cyt	;
Sub(55)	  =  	FRU_cyt	;
Sub(56)	  =  	GLUCOSE_cyt	;
Sub(57)	  =  	NAD_cyt	;
Sub(58)	  =  	NADP_cyt	;
Sub(59)	  =  	ADP_cyt	;
Sub(60)	  =  	NO3_cyt	;
Sub(61)	  =  	PPi_cyt	;
Sub(62)	  =  	Light	;
Sub(63)	  =  	Test5	;
Sub(64)	  =  	Test1	;
Sub(65)	  =  	Test2	;
Sub(66)	  =  	Test3	;
Sub(67)	  =  	PYR_mit	;
Sub(68)	  =  	AcCoA_mit	;
Sub(69)	  =  	OAA_mit	;
Sub(70)	  =  	CIT_mit	;
Sub(71)	  =  	ICIT_mit	;
Sub(72)	  =  	OG_mit	;
Sub(73)	  =  	SuccCoA_mit	;
Sub(74)	  =  	SUCC_mit	;
Sub(75)	  =  	FADH_mit	;
Sub(76)	  =  	FUM_mit	;
Sub(77)	  =  	MAL_mit	;
Sub(78)	  =  	Pi_mit	;
Sub(79)	  =  	ATP_mit	;
Sub(80)	  =  	NADPH_mit	;
Sub(81)	  =  	NADH_mit	;
Sub(82)	  =  	CO2_mit	;
Sub(83)	  =  	OG_cyt	;
Sub(84)	  =  	CIT_cyt	;
Sub(85)	  =  	ICIT_cyt	;
Sub(86)	  =  	GLY_mit	;
Sub(87)	  =  	SER_mit	;
Sub(88)	  =  	NH4_mit	;
Sub(89)	  =  	GLU_cyt	;
Sub(90)	  =  	GLU_chl	;
Sub(91)	  =  	ASP_chl	;
Sub(92)	  =  	ASP_cyt	;

Sub(93)	=	NO2_chl	;
Sub(94)	=	NH4_chl	;
Sub(95)	=	GLN_chl	;
Sub(96)	=	FDH_chl	;
Sub(97)	=	OG_chl	;
Sub(98)	=	ALA_cyt	;
Sub(99)	=	test6	;
Sub(100)	=	NO2_cyt	;
Sub(101)	=	NH4_cyt	;

Sub(102)	=	H2O2_per	;	
Sub(103)	=	CO2_cyt	;	
Sub(104)	=	FOA_per	;	
Sub(105)	=	FOA_mit	;	
Sub(106)	=	mtlTHF_mit	;	
Sub(107)	=	forTHF_mit	;	
Sub(108)	=	mtnTHF_mit	;	

Sub(109)	=	NO3_out  ;
Sub(110)	=	NH4_out  ;
Sub(111)    =   Jmax    ;







%% 
% 30 is an index used for the unit transferring

K = [];

% 1	Rubisco	RuBP+CO2<->2PGA
KM11	=	0.0115;		
KM12	=	0.222;		
KM13	=	0.02;		
KI11    =   0.84   ;   
KI12    =   0.04   ;    
KI13    = 0.075 ;       
KI14    = 0.9   ;       
KI15    = 0.07  ;       

V1		=	 2.93 *30;	


% 2	PGA+ATP <-> ADP + DPGA
KM2_ATP = 0.7;
KM2_ADP = 0.18;
KM2_PGA = 1.6;
KM2_DPGA = 0.8;
KI2_ADP = 0.053;
KE2 = 3.3;  
V2		=	 30.15 * 30 ;	


% 3 DPGA + NADPH ---> GAP + NADP + Pi
KM31a	=	0.004;		
KM32b	=	0.1 ;         

V3		=	 121.2;	


% 4 GAP_chl <---> DHAP     EC 5.3.1.1
KM4_GAP_temp = 0.5;
KM4_DHAP = 1.5;
KE4 = 1/21;

KI4_RUBP = 0.56;
KI4_Pi = 6.3;
KI4_FBP = 2.3;
KI4_PGA = 2.9;
KI4_PGCA = 0.015;

V4 = 92.5926*30;

% 5 GAP + DHAP <---> FBP
KM51	=	0.3	;	    
KM52	=	0.4	;	    
KM53	=	0.02;		
KE5     =   7.1;         

V5		=	1.22*30	    ;	

% 6 FBP <---> F6P + Pi
KM61	=	0.033;		
KI61    = 0.7   ;       
KI62    = 12    ;      
KE6     =   6.66 * 10^5;    

V6		=	0.734*30	;	

KE57 = 1.005 * 0.1;
Km8p5p = 0.118;
Km5p5p = 0.616;
KE810 = 0.8446;
Km5gap = 0.2727;
Km8f6p = 0.5443;
Km8s7p = 0.01576;
Km8gap = 0.09;

% 7 F6P + GAP <--->E4P + Xu5P

V7		=	12.48*30;	

% 8 DHAP + E4P <---> SBP
KM8	    =	0.02;		
KM81    = 0.4   ;      
KM82    = 0.2   ;      
KE8     = 1.017 ;     
V8		=	3.66*30	   ;	

% 9 SBP <---> S7P + Pi
KM9	    =	0.05;		
KI9     = 12    ;      
KI9_S7P	 = 	2	;   
KI9_GCEA	 = 	0.15	;  
KI9_PGCA	 = 	0.01	;   

KE9     =   6.66 * 10^5 ; 

V9		=	19.2;

% 10 S7P + GAP <---> Xu5P + Ri5P
KM10	=	0.5	;	    
KM101   =   0.1 ;       
KM102   = 0.09 ;       
KM103   = 0.015 ;        
KE10    = 1/0.85 ;      

V10		=	V7;	

% Ri5P_chl <---> RU5P_chl     EC 5.1.3.4
% RUBP can enhance its Vmax
KM11_Ri5P = 1.6;
KM11_Ru5P = 1.5;
KE11 = 1/1.2;
KA11_RUBP = 1.2;
V11_temp = 5.5556*30;


% Xu5P_chl <---> Ru5P_chl     EC 5.3.1.16
KM12_Xu5P = 0.5;
KM12_Ru5P = 1;
KE12 = 1/1.2;
V12 = 14.8148 *30;


% 13 Ru5P + ATP <---> RUBP
KM131	=	0.05;		    %	Ru5P	13	Ru5P+ATP<->RuBP+ADP
KM132	=	0.059;		    % 	ATP	13	Ru5P+ATP<->RuBP+ADP
KI131	=	2	;			%	PGA	13	Ru5P+ATP<->RuBP+ADP
KI132	=	0.7	;			%	RuBP	13	Ru5P+ATP<->RuBP+ADP
KI133	=	4	;			%	Pi	13	Ru5P+ATP<->RuBP+ADP
KI134	=	2.5	;			%	ADP	13	Ru5P+ATP<->RuBP+ADP
KI135	=	0.4	;			%	ADP	13	Ru5P+ATP<->RuBP+ADP
KE13    =   6.846 * 10^3;   
V13		=	10.81*30	;	

% 16 ADP + Pi <---> ATP
KM161	=	0.014;		
KM162	=	0.3;
KM163   =   0.3;        
KE16    =   5.734;     
ATP_yield = 1;
V16		=	10.9400*30;      

% FD_chl ----> FDH_chl
KM17_FD = 0.015 ; 
KM17_FDH = 0.010 ;
KE17 = 0.67 ; 
NADPH_yield = 0.5;
V17 = 800 ;

% 18 2*FDH + NADP ----> 2*FD + NADPH
KM18_FDH = 0.01 ;
KM18_NADP = 0.00772 ; 
KE18 = 10; 

V18 = 200;

% 21 F6P_chl <----> G6P_chl   EC 5.3.1.9  PGI
KM_starch1_F6P = 0.3;
KM_starch1_G6P = 8;
KE_starch1 = 4;
V_starch1 =  0.1875*30;

% 22 G6P_chl <---> G1P_chl   EC 5.4.2.2
KM_starch2_G6P = 2;
KM_starch2_G1P = 0.5;
KE_starch2 = 0.25/5*5;
V_starch2 =  0.3750*30;

% 23 ATP + G1P <---> ADPG + PPi
KM231	=	0.031;	
KM232	=	0.045;	
KM233	=	0.14;
KM234	=	0.8;	
KE23	=	7.6 * 10^(-3);	

KI23_Pi = 0.064;
KA23_PGA = 0.18;
V23		=	0.3750 *30 ;

% 24 ADPG ---> starch_Pre
KM241   =   0.2 ;   
KM242   =   0.6 ;   
KE24    =   7.4 * 10^5  ;  
V24     =  0.3*30;




% 25 Starch ---> Hex6P
KE25 = 1.2 * 107;
KM25_Pi = 300;
MaxCoeff = 5;
V25max =  5;

% % Starch_pre ---> Glucose


% DHAP_chl <---> DHAP_cyt
KM313	=	11.84;		
KM32	=	0.25;		
KM33	=	0.075;		
KE31_DHAP = 0.8; 
KE32_PGA = 0.5;
KE33_GAP = 0.8; 

V31		=	2.3438;

% PGA_chl <---> PGA_cyt
V32		=	2.3438;

% GAP_chl <---> GAP_cyt
V33		=	2.3438;


%% Photorespiration
% Reaction: 111: RUBP+O2<-->PGlycolate + PGA

% 112 PGCA ---> GCA + Pi
KM112 = 0.026;
KI1122 = 94;
KI1121 = 2.55;
V112 = 52.41992121*30;

% 113  : Gcea+ATP<-->ADP + PGA
KM1131 = 0.21;
KM1132 = 0.25;
KI113 = 0.36;    
KE113 = 300;    
V113 = 5.715787563*30 ;

% 121 GCA + O2 ---> H2O2 + GOA
KM121 = 0.1;
V121 = 1.456108923*30;

% 122 GOA_cyt + SERine --> HPR + Gly
KM1221 = 0.15;
KM1222 = 2.7;
KI1221 = 33;
KE122 = 5.6;
V122 = 3.306190845 * 3 *30;

% 123 HPR + NADH <---> GCEA + NAD
KM1232 = 0.5/100*100;
KM123 = 0.09;
KI123 = 12;          
KE123 = 1/(4*10^(-6));  
V123 = 10.00978112*30/5;

% 124 GOA + GLU <--->OG + GLY
KM1241 = 0.15;
KM1242 = 1.7;
KI124 = 2;         
KE124 = 607;
V124 = 82.3746;

% 131 2*Gly + NADH <---> Ser + NADH + CO2 + NH4

% GDC EC: 2.1.2.10: glycine + NAD + THF ----> mtlTHF + NADH + CO2 + NH3
KM1311 = 6; 
KM1312 = 0.075; 
KI1311 = 4; 
KI1312 = 0.015; 
KM131_THF = 0.17; 
V131 = 9.979*2*2*8; 

% SHMT EC:2.1.2.1 : glycine + mtlTHF <----> THF + serine
KM132_mtlTHF = 0.1 ; 
KM132_GLY = 0.68 ;
KE132 = 2760; 
V132 = 9; 

%%%%%%%%%%%%  Formate metabolism %%%%%%%%%%%%%%%%%%%%%
% This pathway did not operate in this model

% Glyoxylate + H2O2 ----> H2O + CO2 + FOA бн(cytosol)
K_f1 =0.1*5; % assumed 
% vf1=(K_f1*GOA_cyt*H2O2_per)/(CO2_cyt*FOA_per)  ;

% FOA_per ----> FOA_mit

KMT_FOA = 0.1; % assumed
KET_FOA= 1.2; % assumed
VT_FOA =2;% 2; % assumed

% vT_FOA=VT_FOA*(FOA_per-FOA_mit/KET_FOA )/(FOA_per+KMT_FOA );

% Formate synthetase EC 6.3.4.3 : FOA + ATP + THF <----> ADP + Pi + For-THF бн(mitochondria)

KMf2_ATP = 0.22; % Buttlaire, D.H.; Methods Enzymol. 66, 585-599 (1980) Purification and properties of formyltetrahydrofolate synthetase
KMf2_FOA = 6.7; % Buttlaire, D.H.; Methods Enzymol. 66, 585-599 (1980) Purification and properties of formyltetrahydrofolate synthetase
KMf2_THF = 0.025; % Buttlaire, D.H.; Methods Enzymol. 66, 585-599 (1980) Purification and properties of formyltetrahydrofolate synthetase
KMf2_ADP = 0.13; % Buttlaire, D.H.; Methods Enzymol. 66, 585-599 (1980) Purification and properties of formyltetrahydrofolate synthetase
KMf2_Pi = 5; % Buttlaire, D.H.; Methods Enzymol. 66, 585-599 (1980) Purification and properties of formyltetrahydrofolate synthetase
KMf2_forTHF = 10; % Buttlaire, D.H.; Methods Enzymol. 66, 585-599 (1980) Purification and properties of formyltetrahydrofolate synthetase
KIf2_ADP = 0.13; % assumed
% KEf2 = 
Vf2_FS = 2; % assumed




% vf2=Vf2_FS*(FOA_mit*ATP_mit*THF_mit)/((ATP_mit+KMf2_ATP )*(FOA_mit+KMf2_FOA )*(THF_mit+KMf2_THF));

% CYC: forTHF ----> mtnTHF + H2O бн(mitochondria)  %10-methenylTHF cyclohydrolase (EC 3.5.4.9)

KMf3_forTHF = 0.2;% Suzuki, N.; Iwai, K.; Plant Cell Physiol. 14, 319-327 (1973) The occurrence and properties of methenyltetrahydrofolate cyclohydrolase in plants
KMf3_mtnTHF = 0.04; % Suzuki, N.; Iwai, K.; Plant Cell Physiol. 14, 319-327 (1973) The occurrence and properties of methenyltetrahydrofolate cyclohydrolase in plants
KEf3 = 1/12.7; % enzyme book
Vf3_CYC = 5;% 5;% assumed

% vf3=Vf3_CYC*(forTHF_mit - mtnTHF_mit/KEf3)/(forTHF_mit+KMf3_forTHF );

% DHY: mtnTHF + NADPH ----> NADP + mtlTHF бн(mitochondria)  %5,10-methylene-THF dehydrogenase (EC 1.5.1.5)

KMf4_NADH = 0.0004;%Cossins, E.A.; Wong, K.F.; Roos, A.J.; Phytochemistry 9, 1463-1471 (1970) Plant N5,N10-methylenetetrahydrofolate dehydrogenase: partial purification and some general properties of the enzyme from germinating pea seedlings
KMf4_mtnTHF =  0.79;%Cossins, E.A.; Wong, K.F.; Roos, A.J.; Phytochemistry 9, 1463-1471 (1970) Plant N5,N10-methylenetetrahydrofolate dehydrogenase: partial purification and some general properties of the enzyme from germinating pea seedlings
Vf4_DHY = 5;%5;% assumed
% vf4=Vf4_DHY*(mtnTHF_mit*NADH_mit)/((KMf4_mtnTHF+mtnTHF_mit )*(KMf4_NADH+NADH_mit));


% GCA_chl <---> GCA_per
V2T = 6.4*30 ;
KM1012 = 0.2;
KI1012 = 0.22;

% GCEA_per <---> GCEA_chl
V1T = 5*30;
KM1011 = 0.39;
KI1011 = 0.28;

% Gly_cyt <---> Gly_mit

V_GlyT_mit = 5*30; % assumend
KM_GlyT_mit = 0.9; % assumend

% Ser_mit <---> Ser_cyt
V_SerT_mit = 5*30; % assumend
KM_SerT_mit = 6; % assumend

% the following reactions are assumed for Glycine and Serine pool-sink,
% their parameters were estimated .
% GLY_cyt ---> Gly_cyt_sink
Vm_Gly_cyt_sink = 0.75;
Km_Gly_cyt_sink = 3;

% SER_cyt ---> Ser_cyt_sink
Vm_Ser_cyt_sink = 0.5;
Km_Ser_cyt_sink = 3.335*2;


%% PGA_Branch
% G_chl_1:	PGA<--->P2GA
KM_gchl11	=	0.43;	
KM_gchl12	=	1;	
KE_gchl1	=	1;	
Vm_gchl1	=	1.6*3;

% G_chl_2:	P2GA<--->PEP
KM_gchl21	=	0.025	;	
KM_gchl22	=	5;	
KE_gchl2	=	5.66	;	
Vm_gchl2	=	1.5*3;

% G_chl_3 :	PEP + HCO3 <---> OAA + Pi
KM_gchl31	=	1.03	;	
KM_gchl32	=	1;	
KI_PEPC_MAL_chl = 0.35;
KI_PEPC_GLU_chl = 13.2;
KI_PEPC_ASP_chl = 7.78;
KA_PEPC_G6P_chl = 10;

Vm_gchl3	=	15;

% G_chl_5 :	H + CO2 <---> HCO3
KM_gchl51	=	0.004;
KM_gchl52	=	0.3	;	
Vm_gchl5	=	15;

% PEP_chl ---> sink
KM_gchl7 = 400;
Vm_gchl7	=	0.5;

% MAL_chl ---> sink
KM_gchl8 = 4*10; 
Vm_gchl8 = 0.24;


% MDH-NADP OAA + NADPH ---> MAL + NADP
KM_gchl41	=	0.035;	
KM_gchl42	=	0.26;
KM_gchl43	=	18	;	
KM_gchl44	=	2	;	
KE_gchl4	=	20000;


% G_chl_4 :	OAA + NADPH <---> MAL + NADP+
Vm_gchl4	=	15;	

%      OAA/MAL shuttle from prevous model, but it cann't work well in this
%      model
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

KM_MOT_MAL_chl = 2.7;
KM_MOT_OAA_cyt = 0.17/10;
KE_OMT_chl = 300;
Vm_MOT =60;

%% GT
% G3 DHAPc <---> GAPc
KE_g3_cyt	=	0.05	;  
KMg3_DHAP_cyt	=	0.5	; 
KMg3_GAP_cyt	=	0.5; 
KIg3_P2GA_cyt  = 0.2;
Vmg3_cyt	=	15	;

%51	DHAPc + GAPc <-----> FBPc;
KE_51_cyt	=	12*10; 
KM51_DHAP_cyt	=	0.6; 
KM51_GAP_cyt	=	0.2;  
KM51_FBP_cyt	=	8;

Vm51_cyt	=	1.07*30;	

%52	FBPc -----> F6Pc + Pic

KE_52_cyt	=	6662;
KM52_FBP_cyt	=	0.0025;  
KM52_F6P_cyt	=	0.7	;  
KM52_Pi_cyt	=	12;  
KI52_F26BP_cyt	=	7*10^(-5)	;
KI52_AMP_cyt	=	5	;	

Vm52_cyt	=	1.28*30;

% %53%	F6Pc <-----> G6Pc
% v_53_cyt =  (Vm53_cyt*(F6P_cyt - G6P_cyt/KE_53_cyt ))/(KM53_F6P_cyt*(1+ F6P_cyt/KM53_F6P_cyt  + G6P_cyt/KM53_G6P_cyt ));

% %54%	G6Pc <-----> G1Pc
% v_54_cyt=  (Vm54_cyt*(G6P_cyt - G1P_cyt/KE_54_cyt  ))/(KM54_G6P_cyt *(1+ G6P_cyt/KM54_G6P_cyt  + G1P_cyt/KM54_G1P_cyt  ) );

%55%	G1Pc + UTPc <-----> PPic + UDPGc
KE_55_cyt	=0.31;
KM55_G1P_cyt	=	0.14	;	
KM55_UTP_cyt	=	0.1	;			
KM55_PPi_cyt	=	0.11	;		
KM55_UDPG_cyt	=	0.12;		

Vm55_cyt	=	0.15*30;

%56%	UDPGc + F6Pc <-----> SUCPc + UDPc
KE_56_cyt	=	10;

KM56_UDPG_cyt	=	1.2;
KM56_F6P_cyt	=	0.8;
KM56_SUCP_cyt	=	0.4	;
KM56_UDP_cyt	=	0.7	;
Vm56_cyt	=	0.056*30*2;

%57%	SUCPc <-----> Pic + SUCc
KE_57_cyt	=	780;

KM57_SUCP_cyt	=	0.35	;
KM57_Pi_cyt	=	5	;
KM57_SUC_cyt	=	10	;

Vm57_cyt	=	0.056*30	;

%58%	F26BPc ----> F6Pc + Pic
KM58_F26BP_cyt	=	0.032	;			

KI58_Pi_cyt	=	0.5	;
KI58_F6P_cyt	=	0.1	;
KI58_FBP_cyt	=	5	;	

Vm58_cyt	=	1.02	;

%59%	F6Pc + ATPc ----> F26BPc + ADPc
KM59_F6P_cyt	=	0.55	;
KM59_ATP_cyt	=	5	;
KM59_F26BP_cyt = 0.021;
KM59_ADP_cyt = 0.16;

KI59_PPi_cyt	=	0.5	;		
KI59_PEP_cyt	=	2.5	;			
KI59_DHAP_cyt	=	0.7	;
KI59_PGA_cyt = 5;

KA59_Pi_cyt	=	5	;

KE_59_cyt = 590		;
Vm59_cyt	=   0.0225   ;	

%60%	ATPc + UDPc <-----> UTPc + ADPc
KE_60_cyt	=	16	;	

KM60_ATP_cyt	=	1.66	;
KM60_UDP_cyt	=	0.28	;
KM60_UTP_cyt	=	16	;
KM60_ADP_cyt	=	0.042	;

Vm60_cyt	=	6.1*30;
% 61 PPi---->Pi

KM61_PPi_cyt	=	0.38;
% KM61_Pi_cyt	=	5	;
Vm61_cyt	=	5*30	;

%62%	SUCc -----> Sink

KE_62_cyt	=	5	;
KM62_SUC_cyt	=	40	;

Vm62_cyt	=	2/20*30*10	;



%G91	F6P + PPi <-----> FBP + Pi
KE_g91_cyt	=	3.3;

KMg91_F6P_cyt	=	2.5;
KMg91_PPi_cyt	=	0.05 ;
KMg91_FBP_cyt	=	0.175	; 
KMg91_Pi_cyt	=	0.129	; 

KIg91_Pi_cyt	=	0.78	;
KIg91_PEP_cyt	=	0.5	;	%assumed
KAg91_F26BP_cyt	=	0.0005	;

Vmg91_cyt	=	0.0044*30	;
	

%G92	F6P + ATP -----> FBP + ADP
KE_g92_cyt	=	100;%1	;

KMg92_F6P_cyt	=	0.25	;
KMg92_ATP_cyt	=	0.03	; % cited from enzyme of primary metabolism

KIg92_P2GA_cyt	=	1.3	;
KIg92_PPi_cyt	=	0.41	;
KIg92_PEP_cyt	=	0.22	;

KAg92_Pi_cyt	=	5	;

Vmg92_cyt	=	0.0104 *30	; 

%% these reactions did not operate in this model
%G10	SUC -----> FRU + GLUCOSE 
KMg10_SUC_cyt	=	3.5	;
Vmg10_cyt	=	0;
%G111	FRU + ATP -----> F6P + ADP

KMg111_FRU_cyt	=	0.046	;
KMg111_ATP_cyt	=	0.065	;

Vmg111_cyt	=	0;%98	;

%G112	GLUCOSE + ATP -----> G6P + ADP

KMg112_GLUCOSE_cyt	=	2	;
KMg112_ATP_cyt	=	1	;

Vmg112_cyt	=	0;

%G13	SUC + UDP <-----> FRU + UDPG
KE_g13_cyt	=	1.6	;

KMg13_SUC_cyt	=	50	;
KMg13_UDP_cyt	=	0.5	;
KMg13_FRU_cyt	=	40	;
KMg13_UDPG_cyt	=	5.3	;

Vmg13_cyt	=	0;%	;		5

% %G14	G6P_chl + Pi_cyt <-----> G6P_cyt + Pi_chl
KE_g14_Trans	=	50   ;

KMg14_G6P_chl	=	10	;
KMg14_Pi_cyt	=	5	;
KMg14_G6P_cyt	=	5	;
KMg14_Pi_chl	=	5	;

% Vmg14_Trans	=	0;

%% 

% %G15	G1P_chl + Pi_cyt <-----> G1P_cyt + Pi_chl
KE_g15_Trans	=	50	;

KMg15_G1P_chl	=	10	;
KMg15_Pi_cyt	=	5	;
KMg15_G1P_cyt	=	5	;
KMg15_Pi_chl	=	5	;

% Vmg15_Trans	=	0;%0.1	;

%G41 :	GAPc + NADc + Pic <---> DPGAc + NADHc + 2Hc
KE_g41_cyt	=	1/0.0038	;

KMg41_GAP_cyt	=	0.555;
KMg41_NAD_cyt	=	0.59;
KMg41_Pi_cyt	=	1;
KMg41_DPGA_cyt	=	0.036;
KMg41_NADH_cyt	=	0.061	; 

Vmg41_cyt	=	0.4931	;

%G42 :	DPAGc + ADPc <---> P3GAc + ATPc
KE_g42_cyt	=	3300	;

KMg42_DPGA_cyt	=	0.5	;
KMg42_ADP_cyt	=	0.2	;
KMg42_PGA_cyt	=	1	;
KMg42_ATP_cyt	=	0.48	;

Vmg42_cyt	=	0.593	;

%G5:	GAPc + NADPc + H2O ---> P3GAc + NADPHc + 2Hc
KE_g5_cyt	=	500	;

KMg5_GAP_cyt	=	0.031;
KMg5_NADP_cyt	=	0.017;

Vmg5_cyt	=	0.13*30	;

%G6 :	P3GAc <---> P2GAc
KE_g6_cyt	=	0.15	;

KMg6_PGA_cyt	=	0.324	;
KMg6_P2GA_cyt	=	0.060; %	0.060 in enzymes of primary metabolism

Vmg6_cyt	=	2.6	*3;

%G7 :	P2GAc <---> PEPc + H2Oc
KE_g7_cyt	=	5.66	;

KMg7_P2GA_cyt	=	0.082	;
KMg7_PEP_cyt	=	0.18	;

Vmg7_cyt	=	0.55*10	;

%G81:	PEPc + ADPc + Hc ---> PYRc + ATPc

KMg81_PEP_cyt	=	0.1785	;
KMg81_ADP_cyt	=	0.087;
KIg81_GLU_cyt	=	3.5	;
KIg81_OAA_cyt	=	0.07;

KAg81_ASP_cyt	=	5	;

Vmg81_cyt	=	0.5663*30;

%G821:	PEPc + HCO3c ---> OAAc + Pic

KMg821_PEP_cyt	=	0.19;
KMg821_HCO3_cyt	=	0.21	;




KIg821_MAL_cyt	=	1;% estmated from (2016, Miyao et al.)	;
KIg821_GLU_cyt	=	2;% estmated from (2016, Miyao et al.)	;
KIg821_ASP_cyt	=	0.39	;

KAg821_G6P_cyt	=	5	;

Vmg821_cyt	=	3.125*30;

%G822:	OAAc + NADHc + Hc <---> MALc + NADc

KE_g822_cyt	=	8000	;

KMg822_OAA_cyt	=	0.0081	;
KMg822_NADH_cyt	=	0.0739	;
KMg822_MAL_cyt	=	3	;
KMg822_NAD_cyt	=	0.3;

Vmg822_cyt	=	25*30;

% PPDK: PYR + 2*ATP ---> PEP + PPi + AMP
Vm_PPDK_cyt = 0.04*30;
KM_PPDK_PYR_cyt = 0.082;
KM_PPDK_ATP_cyt = 0.032;
KI_PPDK_PEP_cyt = 0.15;

% G84:ATP ---> ADP + Pi  on the vacuole membrance
KMg84_ATP_cyt =1;
Vmg84_cyt =0.225*30;

%NADH-hydrolysis NADH_cyt + 1.5ADP_cyt + 1.5Pi_cyt ---> NAD + 1.5ATP
Vm_NADs_cyt = 1*30;
KM_NADs_NADH_cyt = 0.033;
KM_NADs_ADP_cyt = 1;
KM_NADs_Pi_cyt = 5;

% NADPH hydrolysis

Vm_NADPs_cyt = 3*30;
KM_NADPs_NADPH_cyt = 0.4;
KM_NADPs_ADP_cyt = 1;
KM_NADPs_Pi_cyt = 2;

% G6P ---> vacuole

%Na1:NADH  + NO3- ---> NAD + NO2- in cytosol

VmNa1_cyt = 0.085 *30;
KMNa1_NO3_cyt = 0.05 ;
KMNa1_NADH_cyt  = 0.007; 
KMNa1_OG_cyt = 0.039;

% OAA_cyt ----> sink
Vm_OAA_to_sink_cyt = 0;% assumed
KMg_OAA_to_sink_cyt = 0.03;% assumed

% MAL_cyt ---> sink
Vm_MAL_to_sink_cyt = 1000;% assumed since a big pool in the cell
KMg_MAL_to_sink_cyt = 1000000;% assumed

% PYR_cyt ---> sink  Please pay attention to the factor that, Pyruvate is a importent substrat of nitrogen assimilation.
% So, the consumption of PYR should be changed in the future.

Vm_PYR_to_sink_cyt = 10; % assumed since this is a hub metabolite in center metabolism
KMg_PYR_to_sink_cyt = 100; % assumed

%% TCA

Vm_T1	 = 12.5;	% T1	PYR + NAD+ + CoASH ----> AcCoA + NADH + CO2
Vm_T2	 = 14.0625;	    % T2	AcCoA + OAA ----> CIT + CoASH
Vm_T3	 = 	7.5;    	% T3	CIT <----> ICIT
Vm_T4_NAD	 = 1.25;	    % T4_NAD	ICIT + NAD+ ---->OG + CO2 +NADH
Vm_T4_NADP  = 1.8750;       %  T4_NADP   ICIT + NADP+ ---->OG + CO2 +NADPH
Vm_T5	 = 0.1875;	    % T5	OG + NAD+ + CoASH ----> SuccCoA + CO2 + NADH
Vm_T6	 = 	1.5	;  % T6	SuccCoA + ADP + Pi ----> Succ + CoASH + ATP
Vm_T7	 = 3.75;   % T7	Succ + FAD <----> FUM + FADH2
Vm_T8	 = 	25	;	% T8	FUM + H2O <----> MAL
Vm_T9	 = 	7.725 ;	% T9	MAL + NAD+ <----> OAA + NADH
Vm_T10	 = 	0.25;  % T10	MAL + NAD+ ----> PYR + NADH + CO2
Vm_T11   =  2 ;   % T12   CIT_cyt <---> ICIT_cyt
Vm_T12   =  0.5775 ;   % T14   ICIT_cyt + NADP<---> OG_cyt + NADPH + CO2
Vm_E1	 = 	0.5	;	% E1	NADH---->NAD+
Vm_E2	 = 	50	;	% E2	FADH----> FAD
Vm_E3	 = 	20;	% E3    NADPH---->NADP+

% mitochondiral transporter
Vm_TCAT_PYR	 = 	1.25	;	
Vm_TCAT_MAL	 = 	62.5;	
Vm_TCAT_OAA	 = 	125	;	
Vm_TCAT_ATP	 = 	87.5;	
Vm_TCAT_CIT	 = 	1	;	
Vm_TCAT_OG	 = 	2.1240	;	

% T1	PYR + NAD+ + CoASH ----> AcCoA + NADH + CO2	
KMT1_PYR_mit = 0.062; 
KMT1_NAD_mit = 0.2; 
KMT1_CoASH_mit = 0.029; 
KiT1_NADH_mit = 0.024;
KiT1_AcCoA_mit = 0.079;
KiT1_Glyoxylate_mit = 0.051;
KiT1_ADP_mit = 0.57;
KiT1_NH4_mit = 0.02;
KiT1_ATP_mit = 0.5;
KaT1_PYR_mit = 0.05;

% T2	AcCoA + OAA ----> CIT + CoASH
KMT2_OAA_mit = 0.0494;
KMT2_AcCoA_mit = 0.0165;

% T3	CIT <----> ICIT	
KMT3_CIT_mit = 0.5; 
KMT3_ICIT_mit = 0.08 ;
KET3 = 0.48; 

% T4_NAD	ICIT + NAD+ ---->OG + CO2 +NADH
KMT4_NAD_NAD_mit = 0.2;
KMT4_NAD_ICIT_mit = 0.12;
KiT4_NAD_NADH_mit = 0.18;
KiT4_NAD_NADPH_mit = 0.26;


% T4_NADP	ICIT + NADP+ ----> OG + CO2 +NADPH(reversible)
KMT4_NADP_NADP_mit = 0.003;
KMT4_NADP_ICIT_mit =  0.004;
KiT4_NADP_NADH_mit = 0.060;
KiT4_NADP_NADPH_mit = 0.005;

% T5	OG + NAD+ + CoASH ----> SuccCoA + CO2 + NADH
KMT5_OG_mit = 0.03;
KMT5_CoASH_mit = 0.014;
KMT6_NAD_mit = 0.2; 

% T6	SuccCoA + ADP + Pi ----> Succ + CoASH + ATP	
KMT6_SuccCoA_mit = 0.0159;
KMT6_ADP_mit = 0.18;
KMT6_Pi_mit = 1; 
KiT6_CIT_mit = 33.8;
KiT6_ICIT_mit = 41.3;
KiT6_CoASH_mit = 0.3071;
KiT6_SUCC_mit = 7.1;
KiT6_FUM_mit = 11.2;
KiT6_MAL_mit = 151.3;
KiT6_OAA_mit = 1.8;
KaT6_OG_mit = 5; 

% T7	Succ + FAD <----> FUM + FADH2
KET7 = 1;

KMT7_Succ_mit = 0.77;
KMT7_FAD_mit = 0.3;


% T8	FUM + H2O <----> MAL
KE_T8 = 5;
KMT8_MAL_mit = 0.45;
KMT8_FUM_mit = 1;
KiT8_OG_mit = 1;
 KiT8_PYR_mit = 5;
KiT8_AcCoA_mit = 0.15;

% T9	MAL + NAD+ <----> OAA + NADH
KE_T9    = 1.29 * 10^(-4);
KMT9_MAL_mit = 0.14;
KMT9_NAD_mit = 0.06;
KMT9_OAA_mit = 0.017;
KMT9_NADH_mit = 0.044;

% T10	MAL + NAD+ ----> PYR + NADH + CO2
KMT10_MAL_mit = 3;
KMT10_NAD_mit = 0.35;
KaT10_CoASH_mit = 0.033;
KaT10_FUM_mit = 1.7;

% T11   CIT_cyt <---> ICIT_cyt
KE_T11 = 1;
KMT11_CIT_cyt =0.5;
KMT11_ICIT_cyt = 0.048;

 % T12   ICIT_cyt + NADP<---> OG_cyt + NADPH + CO2

KMT12_ICIT_cyt = 0.006;
KMT12_NADP_cyt = 0.004;


% E1	NADH + 2.5*ADP + 2.5*Pi ---->NAD+ + 2.5*ATP
KME1_NADH_mit = 0.455;
KME1_ADP_mit = 1;
KME1_Pi_mit = 2;

% E2	FADH----> FAD	
KME2_FADH_mit = 0.5;
KME2_ADP_mit = 1.3;
KME2_Pi_mit = 2.3;

% E3    NADPH_mit + 1.5*ADP + 1.5*Pi ---> NADP + 1.5*ATP 
KME3_NADPH_mit = 0.2;
KME3_ADP_mit = 1.8;
KME3_Pi_mit = 2;

% CIT_sink   CIT_cyt <---> CIT_sink
Vm_CIT_sink_cyt   = 0.002;
KM_CIT_sink_cyt = 0.08;

% TCA_OG_sink   OG_cyt <---> OG_sink

Vm_OG_sink_cyt   = 0.3;
KM_OG_sink_cyt = 50;

% TCAT_PYR:	PYR_cyt ---> PYR_mit
% Vm_TCAT_PYR	 = 	0.001;
KM_TCAT_PYR_cyt	 = 0.15;% The Mitochondrial Pyruvate Carrier KINETICS AND SPECIFICITY FOR SUBSTRATES AND INHIBITORS (Andrew and Halestrap, 1975)

% TCAT_MAL:	MAL_mit + OAA_cyt---> MAL_cyt + OAA_mit
KM_TCAT_OAA_cyt  = 0.007;
KM_TCAT_MAL_mit	 = 2.2;
KE_TCAT_OMT_mit = 100;

	
% TCAT_CIT:	CIT_mit ---> CIT_cyt

KM_TCAT_CIT_mit = 0.5;

% TCAT_OG:	OG_mit ---> OG_cyt
	
KM_TCAT_OG_mit = 0.07;

%% Nitrogen assimilation
% NR:NADH  + NO3- ---> NAD + NO2- in cytosol

Vm_NR_cyt = 1.7 ;
KM_NR_NO3_cyt = 0.05 ;
KM_NR_NADH_cyt  = 0.007;
KM_NR_OG_cyt = 0.039;


% NiR : NO2 + FDH ---->NH4 + FD  Nitrite Reductase EC: 1.7.7.1 NiR

V_NiR_chl = 10;
KM_NiR_NO2_chl = 0.36/100;
KM_NiR_FDH_chl = 0.006;

% GS : NH4 + ATP + GLU---->GLN + ADP + Pi  Glutamine synthetase

V_GS_chl = 50; 
KM_GS_NH4_chl = 0.02;
KM_GS_ATP_chl = 0.6;
KM_GS_GLU_chl = 8.2;

% GOGAT : GLN + KG + FDH---->2*GLU + FD   GOGAT

V_GOGAT_chl =100;
KM_GOGAT_GLN_chl = 0.5;
KM_GOGAT_OG_chl = 0.07;
KM_GOGAT_FDH_chl = 0.003;

% GS-GOGAT

% DiT1: OG_cyt + MAL_chl<---->OG_chl + MAL_cyt

V_DiT1_chl =6.25;
KE_DiT1_chl = 3; 
KM_DiT1_OG_cyt = 0.017; 
KM_DiT1_MAL_chl = 0.35;  

% DiT2: GLU_chl + MAL_cyt<---->GLU_cyt + MAL_chl 
V_DiT2_chl = 75;
KE_DiT2_chl = 0.8;
KM_DiT2_MAL_cyt = 0.3;
KM_DiT2_GLU_chl = 238.5 ;


%% NO2 and NH4 transporter on chloroplastic membrane

% NO2_cyt <---->NO2_chl

V_NO2T_chl = 1; 
KE_NO2T_chl = 5;
KM_NO2T_NO2_cyt = 0.7;

% NH4_mit<--->NH4_cyt
V_NH4T_mit = 25; 
KE_NH4T_mit = 1;
KM_NH4T_NH4_mit = 0.02;

% NH4_cyt <---->NH4_chl

V_NH4T_chl = 15; 
KE_NH4T_chl = 1;
KM_NH4T_NH4_cyt = 0.02;

%% NO3 and NH4 transporter on cellular membrane (import NO2 and NH4 into chloroplast)

% NO3_out <---->NO3_cyt
V_NO3T_cell = 4;
KE_NO3T_cell = 5;
KM_NO3T_NO3_out = 0.1;


% NO3_cyt<--->NO3_sink
V_NO3T_sink_cyt = 0.1; 
KE_NO3T_sink_cyt = 300;
KM_NO3T_NO3_sink = 500;

% NH4_out <---->NH4_cyt
V_NH4T_cell = 1;
KE_NH4T_cell = 1;
KM_NH4T_NH4_out = 0.01;


%  NH4_cyt <---->NH4_sink

V_NH4T_sink_cyt = 1;
KE_NH4T_sink_cyt = 2;
KM_NH4T_NH4_sink = 0.1;


% GPT: Glu + PYR ----> OG + ALA (EC:2.6.1.2)
VmGPT_cyt = 0.15;
KM_GPT_GLU_cyt = 2; 
KM_GPT_PYR_cyt = 0.05; 
KM_GPT_OG_cyt = 0.4; 
KM_GPT_ALA_cyt = 2.5; 
KE_GPT_cyt = 0.9;

% GOT: Glu + OAA ----> OG + ASP (EC:2.6.1.1)
VmGOT_cyt = 10;
KM_GOT_GLU_cyt = 0.5;
KM_GOT_OAA_cyt = 0.06/100; 
KM_GOT_OG_cyt = 0.6; 
KM_GOT_ASP_cyt = 4; 
KE_GOT_cyt = 3.2; 

% Glu_sink_cyt
VmGLU_sink = 0.5*6;
KM_GLU_sink = 300;

% ALA_sink_cyt
VmALA_sink = 0.5;
KM_ALA_sink = 300;

% ASP_sink_cyt
VmASP_sink =0.5;
KM_ASP_sink = 300;

% GLN_sink_chl
VmGLN_sink = 1;
KM_GLN_sink = 300;

% NO2_sink_cyt
VmNO2_sink =100000;
KM_NO2_sink = 1000000;

K(1,1)	 = 	KM11	;
K(1,2)	 = 	KM12	;
K(1,3)	 = 	KM13	;
K(1,4)	 = 	KI11	;
K(1,5)	 = 	KI12	;
K(1,6)	 = 	KI13	;
K(1,7)	 = 	KI14	;
K(1,8)	 = 	KI15	;





K(2,1)	 = 	KM2_ATP	;
K(2,2)	 = 	KM2_ADP	;
K(2,3)	 = 	KM2_PGA	;
K(2,4)	 = 	KM2_DPGA	;
K(2,5)	 = 	KI2_ADP	;
K(2,6)	 = 	KE2	;

K(3,1)	 = 	KM31a	;
K(3,2)	 = 	KM32b	;

K(4,1)	 = 	KM4_GAP_temp	;
K(4,2)	 = 	KM4_DHAP	;
K(4,3)	 = 	KE4	;
K(4,4)	 = 	KI4_RUBP	;
K(4,5)	 = 	KI4_Pi	;
K(4,6)	 = 	KI4_FBP	;
K(4,7)	 = 	KI4_PGA	;
K(4,8)	 = 	KI4_PGCA	;

K(5,1)	 = 	KM51	;
K(5,2)	 = 	KM52	;
K(5,3)	 = 	KM53	;
K(5,4)	 = 	KE5	;

K(6,1)	 = 	KM61	;
K(6,2)	 = 	KI61	;
K(6,3)	 = 	KI62	;
K(6,4)	 = 	KE6	;

K(7,1)	 = 	KE57	;
K(7,2)	 = 	Km8p5p	;
K(7,3)	 = 	Km5p5p	;
K(7,4)	 = 	KE810	;
K(7,5)	 = 	Km5gap	;
K(7,6)	 = 	Km8f6p	;
K(7,7)	 = 	Km8s7p	;
K(7,8)	 = 	Km8gap	;

K(8,1)	 = 	KM8	;
K(8,2)	 = 	KM81	;
K(8,3)	 = 	KM82	;
K(8,4)	 = 	KE8	;

K(9,1)	 = 	KM9	;
K(9,2)	 = 	KI9	;
K(9,3)	 = 	KE9	;
K(9,4)	 = 	KI9_S7P	;
K(9,5)	 = 	KI9_GCEA	;
K(9,6)	 = 	KI9_PGCA	;


K(10,1)	 = 	KM10	;
K(10,2)	 = 	KM101	;
K(10,3)	 = 	KM102	;
K(10,4)	 = 	KM103	;
K(10,5)	 = 	KE10	;

K(11,1)	 = 	KM11_Ri5P	;
K(11,2)	 = 	KM11_Ru5P	;
K(11,3)	 = 	KE11	;
K(11,4)	 = 	KA11_RUBP	;

K(12,1)	 =	KM12_Xu5P	;
K(12,2)	 =	KM12_Ru5P	;
K(12,3)	 =	KE12	;

K(13,1)	 =	KM131	;
K(13,2)	 =	KM132	;
K(13,3)	 =	KI131	;
K(13,4)	 =	KI132	;
K(13,5)	 =	KI133	;
K(13,6)	 =	KI134	;
K(13,7)	 =	KI135	;
K(13,8)	 =	KE13	;

K(16,1)	 =	KM161	;
K(16,2)	 =	KM162	;
K(16,3)	 =	KM163	;
K(16,4)	 =	KE16	;
% K(16,5)  =  ATP_yield;

K(17,1)	 =	KM17_FD	;
K(17,2)	 =	KM17_FDH	;
K(17,3)	 =	KE17	;
% K(17,4)	 =	NADPH_yield	;

K(21,1)	 =	KM_starch1_F6P	;
K(21,2)	 =	KM_starch1_G6P	;
K(21,3)	 =	KE_starch1	;

K(22,1)	 =	KM_starch2_G6P	;
K(22,2)	 =	KM_starch2_G1P	;
K(22,3)	 =	KE_starch2	;

K(23,1)	 =	KM231	;
K(23,2)	 =	KM232	;
K(23,3)	 =	KM233	;
K(23,4)	 =	KM234	;
K(23,5)	 =	KE23	;
K(23,6)	 =	KI23_Pi	;
K(23,7)	 =	KA23_PGA	;

K(24,1)	 =	KM241	;
K(24,2)	 =	KM242	;
K(24,3)	 =	KE24	;

K(25,1)	 =	KE25	;
K(25,2)	 =	KM25_Pi	;
K(25,3)	 =	MaxCoeff	;

K(31,1)	 =	KM313	;
K(31,2)	 =	KE31_DHAP	;
K(32,1)	 =	KM32	;
K(32,2)	 =	KE32_PGA	;
K(33,1)	 =	KM33	;
K(33,2)	 =	KE33_GAP	;

K(34,1)	 =	KM112	;
K(34,2)	 =	KI1122	;
K(34,3)	 =	KI1121	;

K(35,1)	 =	KM1131	;
K(35,2)	 =	KM1132	;
K(35,3)	 =	KI113	;
K(35,4)	 =	KE113	;

K(36,1)	 =	KM121	;

K(37,1)	 =	KM1221	;
K(37,2)	 =	KM1222	;
K(37,3)	 =	KI1221	;
K(37,4)	 =	KE122	;

K(38,1)	 =	KM1232	;
K(38,2)	 =	KM123	;
K(38,3)	 =	KI123	;
K(38,4)	 =	KE123	;

K(39,1)	 =	KM1241	;
K(39,2)	 =	KM1242	;
K(39,3)	 =	KI124	;
K(39,4)	 =	KE124	;

K(40,1)	 =	KM1311	;
K(40,2)	 =	KM1312	;
K(40,3)	 =	KI1311	;
K(40,4)	 =	KI1312	;
K(40,5)  =  KM131_THF   ;

K(41,1)	 =	KM1012	;
K(41,2)	 =	KI1012	;

K(42,1)	 =	KM1011	;
K(42,2)	 =	KI1011	;

K(43,1)	 =	KM_GlyT_mit	;

K(44,1)	 =	KM_SerT_mit	;

K(45,1)	 = 	Km_Gly_cyt_sink	;

K(46,1)	 = 	Km_Ser_cyt_sink	;

K(47,1)	 = 	KM_gchl11	;
K(47,2)	 = 	KM_gchl12	;
K(47,3)	 = 	KE_gchl1	;

K(48,1)	 = 	KM_gchl21	;
K(48,2)	 = 	KM_gchl22	;
K(48,3)	 = 	KE_gchl2	;

K(49,1)	 = 	KM_gchl31	;
K(49,2)	 = 	KM_gchl32	;
K(49,3)	 = 	KI_PEPC_MAL_chl	;
K(49,4)	 = 	KI_PEPC_GLU_chl	;
K(49,5)	 = 	KI_PEPC_ASP_chl	;
K(49,6)	 = 	KA_PEPC_G6P_chl	;

K(50,1)	 = 	KM_gchl51	;
K(50,2)	 = 	KM_gchl52	;

K(51,1)	 = 	KM_gchl7	;

K(52,1)	 = 	KM_gchl8	;

K(53,1)	 = 	KM_gchl41	;
K(53,2)	 = 	KM_gchl42	;
K(53,3)	 = 	KM_gchl43	;
K(53,4)	 = 	KM_gchl44	;
K(53,5)	 = 	KE_gchl4	;

K(54,1)	 = 	KM_MOT_MAL_chl	;
K(54,2)	 = 	KM_MOT_OAA_cyt	;
K(54,3)	 = 	KE_OMT_chl	;

K(55,1)	 = 	KE_g3_cyt	;
K(55,2)	 = 	KMg3_DHAP_cyt	;
K(55,3)	 = 	KMg3_GAP_cyt	;
K(55,4)	 = 	KIg3_P2GA_cyt	;

K(56,1)	 = 	KE_51_cyt	;
K(56,2)	 = 	KM51_DHAP_cyt	;
K(56,3)	 = 	KM51_GAP_cyt	;
K(56,4)	 = 	KM51_FBP_cyt	;

K(57,1)	 = 	KE_52_cyt	;
K(57,2)	 = 	KM52_FBP_cyt	;
K(57,3)	 = 	KM52_F6P_cyt	;
K(57,4)	 = 	KM52_Pi_cyt	;
K(57,5)	 = 	KI52_F26BP_cyt	;
K(57,6)	 = 	KI52_AMP_cyt	;

K(58,1)	 = 	KE_55_cyt	;
K(58,2)	 = 	KM55_G1P_cyt	;
K(58,3)	 = 	KM55_UTP_cyt	;
K(58,4)	 = 	KM55_PPi_cyt	;
K(58,5)	 = 	KM55_UDPG_cyt	;

K(59,1)	 = 	KE_56_cyt	;
K(59,2)	 = 	KM56_UDPG_cyt	;
K(59,3)	 = 	KM56_F6P_cyt	;
K(59,4)	 = 	KM56_SUCP_cyt	;
K(59,5)	 = 	KM56_UDP_cyt	;

K(60,1)	 = 	KE_57_cyt	;
K(60,2)	 = 	KM57_SUCP_cyt	;
K(60,3)	 = 	KM57_Pi_cyt	;
K(60,4)	 = 	KM57_SUC_cyt	;

K(61,1)	 = 	KM58_F26BP_cyt	;
K(61,2)	 = 	KI58_Pi_cyt	;
K(61,3)	 = 	KI58_F6P_cyt	;
K(61,4)	 = 	KI58_FBP_cyt	;

K(62,1)	 = 	KM59_F6P_cyt	;
K(62,2)	 = 	KM59_ATP_cyt	;
K(62,3)	 = 	KM59_F26BP_cyt	;
K(62,4)	 = 	KM59_ADP_cyt	;
K(62,5)	 = 	KI59_PPi_cyt	;
K(62,6)	 = 	KI59_PEP_cyt	;
K(62,7)	 = 	KI59_DHAP_cyt	;
K(62,8)	 = 	KI59_PGA_cyt	;
K(62,9)	 = 	KA59_Pi_cyt	;
K(62,10)	 = 	KE_59_cyt	;

K(63,1)	 = 	KE_60_cyt	;
K(63,2)	 = 	KM60_ATP_cyt	;
K(63,3)	 = 	KM60_UDP_cyt	;
K(63,4)	 = 	KM60_UTP_cyt	;
K(63,5)	 = 	KM60_ADP_cyt	;

K(64,1)	 = 	KM61_PPi_cyt	;

K(65,1)	 = 	KE_62_cyt	;
K(65,2)	 = 	KM62_SUC_cyt	;

K(66,1)	 = 	KE_g91_cyt	;
K(66,2)	 = 	KMg91_F6P_cyt	;
K(66,3)	 = 	KMg91_PPi_cyt	;
K(66,4)	 = 	KMg91_FBP_cyt	;
K(66,5)	 = 	KMg91_Pi_cyt	;
K(66,6)	 = 	KIg91_Pi_cyt	;
K(66,7)	 = 	KIg91_PEP_cyt	;
K(66,8)	 = 	KAg91_F26BP_cyt	;

K(67,1)	 = 	KE_g92_cyt	;
K(67,2)	 = 	KMg92_F6P_cyt	;
K(67,3)	 = 	KMg92_ATP_cyt	;
K(67,4)	 = 	KIg92_P2GA_cyt	;
K(67,5)	 = 	KIg92_PPi_cyt	;
K(67,6)	 = 	KIg92_PEP_cyt	;
K(67,7)	 = 	KAg92_Pi_cyt	;

K(68,1)	 = 	KMg10_SUC_cyt	;

K(69,1)	 = 	KMg111_FRU_cyt	;
K(69,2)	 = 	KMg111_ATP_cyt	;

K(70,1)	 = 	KMg112_GLUCOSE_cyt	;
K(70,2)	 = 	KMg112_ATP_cyt	;

K(71,1)	 = 	KE_g13_cyt	;
K(71,2)	 = 	KMg13_SUC_cyt	;
K(71,3)	 = 	KMg13_UDP_cyt	;
K(71,4)	 = 	KMg13_FRU_cyt	;
K(71,5)	 = 	KMg13_UDPG_cyt	;




K(72,1)	 = 	KE_g14_Trans	;
K(72,2)	 = 	KMg14_G6P_chl	;
K(72,3)	 = 	KMg14_Pi_cyt	;
K(72,4)	 = 	KMg14_G6P_cyt	;
K(72,5)	 = 	KMg14_Pi_chl	;

K(73,1)	 = 	KE_g15_Trans	;
K(73,2)	 = 	KMg15_G1P_chl	;
K(73,3)	 = 	KMg15_Pi_cyt	;
K(73,4)	 = 	KMg15_G1P_cyt	;
K(73,5)	 = 	KMg15_Pi_chl	;

K(76,1)	 = 	KE_g41_cyt	;
K(76,2)	 = 	KMg41_GAP_cyt	;
K(76,3)	 = 	KMg41_NAD_cyt	;
K(76,4)	 = 	KMg41_Pi_cyt	;
K(76,5)	 = 	KMg41_DPGA_cyt	;
K(76,6)	 = 	KMg41_NADH_cyt	;

K(77,1)	 = 	KE_g42_cyt	;
K(77,2)	 = 	KMg42_DPGA_cyt	;
K(77,3)	 = 	KMg42_ADP_cyt	;
K(77,4)	 = 	KMg42_PGA_cyt	;
K(77,5)	 = 	KMg42_ATP_cyt	;

K(78,1)	 = 	KE_g5_cyt	;
K(78,2)	 = 	KMg5_GAP_cyt	;
K(78,3)	 = 	KMg5_NADP_cyt	;

K(79,1)	 = 	KE_g6_cyt	;
K(79,2)	 = 	KMg6_PGA_cyt	;
K(79,3)	 = 	KMg6_P2GA_cyt	;

K(80,1)	 = 	KE_g7_cyt	;
K(80,2)	 = 	KMg7_P2GA_cyt	;
K(80,3)	 = 	KMg7_PEP_cyt	;

K(81,1)	 = 	KMg81_PEP_cyt	;
K(81,2)	 = 	KMg81_ADP_cyt	;
K(81,3)	 = 	KIg81_GLU_cyt	;
K(81,4)	 = 	KIg81_OAA_cyt	;
K(81,5)	 = 	KAg81_ASP_cyt	;

K(82,1)	 = 	KMg821_PEP_cyt	;
K(82,2)	 = 	KMg821_HCO3_cyt	;
K(82,3)	 = 	KIg821_MAL_cyt	;
K(82,4)	 = 	KIg821_GLU_cyt	;
K(82,5)	 = 	KIg821_ASP_cyt	;
K(82,6)	 = 	KAg821_G6P_cyt	;

K(83,1)	 = 	KE_g822_cyt	;
K(83,2)	 = 	KMg822_OAA_cyt	;
K(83,3)	 = 	KMg822_NADH_cyt	;
K(83,4)	 = 	KMg822_MAL_cyt	;
K(83,5)	 = 	KMg822_NAD_cyt	;

K(84,1)	 = 	KM_PPDK_PYR_cyt	;
K(84,2)	 = 	KM_PPDK_ATP_cyt	;
K(84,3)	 = 	KI_PPDK_PEP_cyt	;

K(85,1)	 = 	KMg84_ATP_cyt	;

K(86,1)	 = 	KM_NADs_NADH_cyt	;
K(86,2)	 = 	KM_NADs_ADP_cyt	;
K(86,3)	 = 	KM_NADs_Pi_cyt	;

K(87,1)	 = 	KM_NADPs_NADPH_cyt	;
K(87,2)	 = 	KM_NADPs_ADP_cyt	;
K(87,3)	 = 	KM_NADPs_Pi_cyt	;

K(88,1)	 = 	KMNa1_NO3_cyt	;
K(88,2)	 = 	KMNa1_NADH_cyt	;
K(88,3)	 = 	KMNa1_OG_cyt	;

K(89,1)	 = 	KMg_OAA_to_sink_cyt	;

K(90,1)	 = 	KMg_MAL_to_sink_cyt	;

K(91,1)	 = 	KMg_PYR_to_sink_cyt	;

K(92,1)	 = 	KMT1_PYR_mit	;
K(92,2)	 = 	KMT1_NAD_mit	;
K(92,3)	 = 	KMT1_CoASH_mit	;
K(92,4)	 = 	KiT1_NADH_mit	;
K(92,5)	 = 	KiT1_AcCoA_mit	;
K(92,6)	 = 	KiT1_Glyoxylate_mit	;
K(92,7)	 = 	KiT1_ADP_mit	;
K(92,8)	 = 	KiT1_NH4_mit	;
K(92,9)	 = 	KiT1_ATP_mit	;
K(92,10)	 = 	KaT1_PYR_mit	;

K(93,1)	 = 	KMT2_OAA_mit	;
K(93,2)	 = 	KMT2_AcCoA_mit	;

K(94,1)	 = 	KMT3_CIT_mit	;
K(94,2)	 = 	KMT3_ICIT_mit	;
K(94,3)	 = 	KET3	;

K(95,1)	 = 	KMT4_NAD_NAD_mit	;
K(95,2)	 = 	KMT4_NAD_ICIT_mit	;
K(95,3)	 = 	KiT4_NAD_NADH_mit	;
K(95,4)	 = 	KiT4_NAD_NADPH_mit	;

K(96,1)	 = 	KMT4_NADP_NADP_mit	;
K(96,2)	 = 	KMT4_NADP_ICIT_mit	;
K(96,3)	 = 	KiT4_NADP_NADH_mit	;
K(96,4)	 = 	KiT4_NADP_NADPH_mit	;

K(97,1)	 = 	KMT5_OG_mit	;
K(97,2)	 = 	KMT5_CoASH_mit	;
K(97,3)	 = 	KMT6_NAD_mit	;

K(98,1)	 = 	KMT6_SuccCoA_mit	;
K(98,2)	 = 	KMT6_ADP_mit	;
K(98,3)	 = 	KMT6_Pi_mit	;
K(98,4)	 = 	KiT6_CIT_mit	;
K(98,5)	 = 	KiT6_ICIT_mit	;
K(98,6)	 = 	KiT6_CoASH_mit	;
K(98,7)	 = 	KiT6_SUCC_mit	;
K(98,8)	 = 	KiT6_FUM_mit	;
K(98,9)	 = 	KiT6_MAL_mit	;
K(98,10)	 = 	KiT6_OAA_mit	;
K(98,11)	 = 	KaT6_OG_mit	;

K(99,1)	 = 	KET7	;
K(99,2)	 = 	KMT7_Succ_mit	;
K(99,3)	 = 	KMT7_FAD_mit	;

K(100,1)	 = 	KE_T8	;
K(100,2)	 = 	KMT8_MAL_mit	;
K(100,3)	 = 	KMT8_FUM_mit	;
K(100,4)	 = 	KiT8_OG_mit	;
K(100,5)	 = 	KiT8_PYR_mit	;
K(100,6)	 = 	KiT8_AcCoA_mit	;

K(101,1)	 = 	KE_T9	;
K(101,2)	 = 	KMT9_MAL_mit	;
K(101,3)	 = 	KMT9_NAD_mit	;
K(101,4)	 = 	KMT9_OAA_mit	;
K(101,5)	 = 	KMT9_NADH_mit	;

K(102,1)	 = 	KMT10_MAL_mit	;
K(102,2)	 = 	KMT10_NAD_mit	;
K(102,3)	 = 	KaT10_CoASH_mit	;
K(102,4)	 = 	KaT10_FUM_mit	;

K(103,1)	 = 	KE_T11	;
K(103,2)	 = 	KMT11_CIT_cyt	;
K(103,3)	 = 	KMT11_ICIT_cyt	;

K(104,1)	 = 	KMT12_ICIT_cyt	;
K(104,2)	 = 	KMT12_NADP_cyt	;

K(105,1)	 = 	KME1_NADH_mit	;
K(105,2)	 = 	KME1_ADP_mit	;
K(105,3)	 = 	KME1_Pi_mit	;

K(106,1)	 = 	KME2_FADH_mit	;
K(106,2)	 = 	KME2_ADP_mit	;
K(106,3)	 = 	KME2_Pi_mit	;

K(107,1)	 = 	KME3_NADPH_mit	;
K(107,2)	 = 	KME3_ADP_mit	;
K(107,3)	 = 	KME3_Pi_mit	;

K(108,1)	 = 	KM_CIT_sink_cyt	;

K(109,1)	 = 	KM_OG_sink_cyt	;

K(110,1)	 = 	KM_TCAT_PYR_cyt	;

K(111,1)	 = 	KM_TCAT_OAA_cyt	;
K(111,2)	 = 	KM_TCAT_MAL_mit	;
K(111,3)	 = 	KE_TCAT_OMT_mit	;

K(112,1)	 = 	KM_TCAT_OAA_cyt	;

K(113,1)	 = 	KM_TCAT_CIT_mit	;

K(114,1)	 = 	KM_TCAT_OG_mit	;

K(115,1)	 = 	KM_NR_NO3_cyt	;
K(115,2)	 = 	KM_NR_NADH_cyt	;
K(115,3)	 = 	KM_NR_OG_cyt	;

K(116,1)	 = 	KM_NiR_NO2_chl	;
K(116,2)	 = 	KM_NiR_FDH_chl	;

K(117,1)	 = 	KM_GS_NH4_chl	;
K(117,2)	 = 	KM_GS_ATP_chl	;
K(117,3)	 = 	KM_GS_GLU_chl	;

K(118,1)	 = 	KM_GOGAT_GLN_chl	;
K(118,2)	 = 	KM_GOGAT_OG_chl	;
K(118,3)	 = 	KM_GOGAT_FDH_chl	;

K(119,1)	 = 	KE_DiT1_chl	;
K(119,2)	 = 	KM_DiT1_OG_cyt	;
K(119,3)	 = 	KM_DiT1_MAL_chl	;

K(120,1)	 = 	KE_DiT2_chl	;
K(120,2)	 = 	KM_DiT2_MAL_cyt	;
K(120,3)	 = 	KM_DiT2_GLU_chl	;

K(121,1)	 = 	KE_NO2T_chl	;
K(121,2)	 = 	KM_NO2T_NO2_cyt	;

K(122,1)	 = 	KE_NH4T_mit	;
K(122,2)	 = 	KM_NH4T_NH4_mit	;

K(123,1)	 = 	KE_NH4T_chl	;
K(123,2)	 = 	KM_NH4T_NH4_cyt	;

K(124,1)	 = 	KE_NO3T_cell	;
K(124,2)	 = 	KM_NO3T_NO3_out	;

K(125,1)	 = 	KE_NH4T_cell	;
K(125,2)	 = 	KM_NH4T_NH4_out	;

K(126,1)	 = 	KE_NH4T_sink_cyt	;
K(126,2)	 = 	KM_NH4T_NH4_sink	;

K(127,1)	 = 	KM_GPT_GLU_cyt	;
K(127,2)	 = 	KM_GPT_PYR_cyt	;
K(127,3)	 = 	KM_GPT_OG_cyt	;
K(127,4)	 = 	KM_GPT_ALA_cyt	;
K(127,5)	 = 	KE_GPT_cyt	;

K(128,1)	 = 	KM_GOT_GLU_cyt	;
K(128,2)	 = 	KM_GOT_OAA_cyt	;
K(128,3)	 = 	KM_GOT_OG_cyt	;
K(128,4)	 = 	KM_GOT_ASP_cyt	;
K(128,5)	 = 	KE_GOT_cyt	;

K(129,1)	 = 	KM_GLU_sink	;

K(130,1)	 = 	KM_ALA_sink	;

K(131,1)	 = 	KM_ASP_sink	;

K(132,1)	 = 	KM_GLN_sink	;

K(133,1)	 = 	KM_NO2_sink	;

K(134,1)	 = 	KM132_mtlTHF	;
K(134,2)	 = 	KM132_GLY	;
K(134,3)	 = 	KE132	;

K(135,1)	 = 	K_f1	;

K(136,1)	 = 	KMT_FOA	;

K(136,2)	 = 	KET_FOA	;

K(137,1)	 = 	KMf2_ATP	;
K(137,2)	 = 	KMf2_FOA	;
K(137,3)	 = 	KMf2_THF	;
K(137,4)	 = 	KMf2_ADP	;
K(137,5)	 = 	KMf2_Pi	;
K(137,6)	 = 	KMf2_forTHF	;
K(137,7)	 = 	KIf2_ADP	;

K(138,1)	 = 	KMf3_forTHF	;
K(138,2)	 = 	KMf3_mtnTHF	;
K(138,3)	 = 	KEf3	;

K(139,1)	 = 	KMf4_NADH	;
K(139,2)	 = 	KMf4_mtnTHF	;

K(140,1)	 = 	KE_NO3T_sink_cyt	;
K(140,2)	 = 	KM_NO3T_NO3_sink	;

%%
Vmax = [];%zeros(1,131);
Vmax(1)	 = 	V1	;
Vmax(2)	 = 	V2	;
Vmax(3)	 = 	V3	;
Vmax(4)	 = 	V4	;
Vmax(5)	 = 	V5	;
Vmax(6)	 = 	V6	;
Vmax(7)	 = 	V7	;
Vmax(8)	 = 	V8	;
Vmax(9)	 = 	V9	;
Vmax(10)	 = 	V10	;
Vmax(11)	 = 	V11_temp	;
Vmax(12)	 = 	V12	;
Vmax(13)	 = 	V13	;
% Vmax(14)	 = 	V14	;
% Vmax(15)	 = 	V15	;
Vmax(16)	 = 	V16	;
Vmax(17)	 = 	V17	;
Vmax(18)	 = 	V18	;
% Vmax(19)	 = 	V19	;
% Vmax(20)	 = 	V20	;
Vmax(21)	 = 	V_starch1	;
Vmax(22)	 = 	V_starch2	;
Vmax(23)	 = 	V23	;
Vmax(24)	 = 	V24	;
Vmax(25)	 = 	V25max	;
% Vmax(26)	 = 	V26	;
% Vmax(27)	 = 	V27	;
% Vmax(28)	 = 	V28	;
% Vmax(29)	 = 	V29	;
% Vmax(30)	 = 	V30	;
Vmax(31)	 = 	V31	;
Vmax(32)	 = 	V32	;
Vmax(33)	 = 	V33	;
			
Vmax(34)	 = 	V112	;
Vmax(35)	 = 	V113	;
Vmax(36)	 = 	V121	;
Vmax(37)	 = 	V122	;
Vmax(38)	 = 	V123	;
Vmax(39)	 = 	V124	;
Vmax(40)	 = 	V131	;
Vmax(41)	 = 	V2T	;
Vmax(42)	 = 	V1T	;
Vmax(43)	 = 	V_GlyT_mit	;
Vmax(44)	 = 	V_SerT_mit	;
Vmax(45)	 = 	Vm_Gly_cyt_sink	;
Vmax(46)	 = 	Vm_Ser_cyt_sink	;
			
Vmax(47)	 = 	Vm_gchl1	;
Vmax(48)	 = 	Vm_gchl2	;
Vmax(49)	 = 	Vm_gchl3	;
Vmax(50)	 = 	Vm_gchl5	;
Vmax(51)	 = 	Vm_gchl7	;
Vmax(52)	 = 	Vm_gchl8	;
Vmax(53)	 = 	Vm_gchl4	;
Vmax(54)	 = 	Vm_MOT	;
			
Vmax(55)	 = 	Vmg3_cyt	;
Vmax(56)	 = 	Vm51_cyt	;
Vmax(57)	 = 	Vm52_cyt	;
Vmax(58)	 = 	Vm55_cyt	;
Vmax(59)	 = 	Vm56_cyt	;
Vmax(60)	 = 	Vm57_cyt	;
Vmax(61)	 = 	Vm58_cyt	;
Vmax(62)	 = 	Vm59_cyt	;
Vmax(63)	 = 	Vm60_cyt	;
Vmax(64)	 = 	Vm61_cyt	;
Vmax(65)	 = 	Vm62_cyt	;
Vmax(66)	 = 	Vmg91_cyt	;
Vmax(67)	 = 	Vmg92_cyt	;
			
Vmax(68)	 = 	Vmg10_cyt	;
Vmax(69)	 = 	Vmg111_cyt	;
Vmax(70)	 = 	Vmg112_cyt	;
Vmax(71)	 = 	Vmg13_cyt	;
% Vmax(72)	 = 	Vmg14_cyt	;
% Vmax(73)	 = 	Vmg15_cyt	;
			
Vmax(74)	 = 	Vmg41_cyt	;
Vmax(75)	 = 	Vmg42_cyt	;
Vmax(76)	 = 	Vmg5_cyt	;
Vmax(77)	 = 	Vmg6_cyt	;
Vmax(78)	 = 	Vmg7_cyt	;
Vmax(79)	 = 	Vmg81_cyt	;
Vmax(80)	 = 	Vmg821_cyt	;
Vmax(81)	 = 	Vmg822_cyt	;
Vmax(82)	 = 	Vm_PPDK_cyt	;
Vmax(83)	 = 	Vmg84_cyt	;
Vmax(84)	 = 	Vm_NADs_cyt	;
Vmax(85)	 = 	Vm_NADPs_cyt	;
Vmax(86)	 = 	VmNa1_cyt	;
Vmax(87)	 = 	Vm_OAA_to_sink_cyt	;
Vmax(88)	 = 	Vm_MAL_to_sink_cyt	;
Vmax(89)	 = 	Vm_PYR_to_sink_cyt	;
			
Vmax(90)	 = 	Vm_T1	;
Vmax(91)	 = 	Vm_T2	;
Vmax(92)	 = 	Vm_T3	;
Vmax(93)	 = 	Vm_T4_NAD	;
Vmax(94)	 = 	Vm_T4_NADP	;
Vmax(95)	 = 	Vm_T5	;
Vmax(96)	 = 	Vm_T6	;
Vmax(97)	 = 	Vm_T7	;
Vmax(98)	 = 	Vm_T8	;
Vmax(99)	 = 	Vm_T9	;
Vmax(100)	 = 	Vm_T10	;
Vmax(101)	 = 	Vm_T11	;
Vmax(102)	 = 	Vm_T12	;
Vmax(103)	 = 	Vm_E1	;
Vmax(104)	 = 	Vm_E2	;
Vmax(105)	 = 	Vm_E3	;
Vmax(106)	 = 	Vm_CIT_sink_cyt	;
Vmax(107)	 = 	Vm_OG_sink_cyt	;
Vmax(108)	 = 	Vm_TCAT_PYR	;
Vmax(109)	 = 	Vm_TCAT_MAL	;
Vmax(110)	 = 	Vm_TCAT_OAA	;
Vmax(111)	 = 	Vm_TCAT_ATP	;
Vmax(112)	 = 	Vm_TCAT_CIT	;
Vmax(113)	 = 	Vm_TCAT_OG	;
			
Vmax(114)	 = 	Vm_NR_cyt	;
Vmax(115)	 = 	V_NiR_chl	;
Vmax(116)	 = 	V_GS_chl	;
Vmax(117)	 = 	V_GOGAT_chl	;
Vmax(118)	 = 	V_DiT1_chl	;
Vmax(119)	 = 	V_DiT2_chl	;
Vmax(120)	 = 	V_NO2T_chl	;
Vmax(121)	 = 	V_NH4T_mit	;
Vmax(122)	 = 	V_NH4T_chl	;
Vmax(123)	 = 	V_NO3T_cell	;
Vmax(124)	 = 	V_NH4T_cell	;
Vmax(125)	 = 	V_NH4T_sink_cyt	;
Vmax(126)	 = 	VmGPT_cyt	;
Vmax(127)	 = 	VmGOT_cyt	;
Vmax(128)	 = 	VmGLU_sink	;
Vmax(129)	 = 	VmALA_sink	;
Vmax(130)	 = 	VmASP_sink	;
Vmax(131)	 = 	VmGLN_sink	;
Vmax(132)	 = 	VmNO2_sink	;
Vmax(133)	=	V132	;
Vmax(134)	=	VT_FOA	;
Vmax(135)	=	Vf2_FS	;
Vmax(136)	=	Vf3_CYC	;
Vmax(137)	=	Vf4_DHY	;
Vmax(138)	=	ATP_yield	;
Vmax(139)	=	NADPH_yield	;
Vmax(140)	=	V_NO3T_sink_cyt	;

end

