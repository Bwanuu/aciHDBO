function  file = field_name(CO2,Light,Genotype,Substrate,Flux,Constant_flux,Gas_rate)

data_file_name = [Genotype,'_C',num2str(CO2),'_L',num2str(Light)];
data_file = [data_file_name,'.mat'];

struct('CO2',CO2,'Light',Light,'Genotype',Genotype,'Substrate',Substrate,'Flux',Flux,...
   'Constant_flux',Constant_flux,...
    'Gas_rate',Gas_rate);

save(data_file,'data_file_name','CO2','Light','Genotype','Substrate','Flux','Constant_flux','Gas_rate');
file  = data_file_name;
end