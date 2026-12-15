/* cap input rows for the captured run */
options obs=100;

/* stand-in for bchc_2dmt00.sas7bdat: 3 cities x 5 groups x 3 years x 2 simulated mortality rates */
data work.bchc_mock;
	length Place $30 Race_Ethnicity $10;
	array pl{3} $30 _temporary_ ('Chicago, Il' 'Phoenix, AZ' 'Seattle, WA');
	array rc{5} $10 _temporary_ ('All' 'Asian/PI' 'Black' 'Hispanic' 'White');
	array re{5} _temporary_ (0 -0.5 0.4 -0.1 0.05);
	call streaminit(2013);
	do i = 1 to 3;
		do j = 1 to 5;
			do Year = 2013 to 2015;
				do rep = 1 to 2;
					Place = pl{i};
					Race_Ethnicity = rc{j};
					Mortality = round(exp(3 + re{j} + 0.15*i + 0.03*(Year-2013) + rand('normal',0,0.2)), 0.1);
					output;
				end;
			end;
		end;
	end;
	drop i j rep;
run;
