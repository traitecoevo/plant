#params <- function(){

#canopy shape parameters from Yokozawa et al 1995
p.eta=12;

#ratio leaf area to sapwood area
p.theta=1/4669;
p.theta=1/10000;


#height  - leaf mass scaling
p.a_l1=5.44;
p.a_l2=0.306;

#root leaf scaling
p.a_r1=0.07;

#scaling of leaf turnover(/yr) to LMA
p.k_l=0.4565855*0.5;  #TROPICAL RATe

#scaling of stem turnover(/yr) to wood desnity
p.k_s = 0.2;

p.a_b1= 0.17;

#nitrogen concentrations & photosynthesis
p.n_area=1.87E-3;    #leaf kg/m2
p.a_p1=151.177775377968;
p.a_p2=0.204716166503633;

#respiration rates
p.r_l = 2.1e4 * 1.87e-3 / 0.1978791; #mol / kg / yr
p.r_s = 4012/608;  #mol / m3 / yr
p.r_r = 217;   #mol / kg / yr
p.r_b = 2*p.r_s;

#carbon conversion parameter
p.a_y = 0.7;
p.a_bio= 12E-3/0.49;

#turnover
p.k_b = 0.2;
p.k_r = 1.0;

#REPRODUCTION
p.a_f1=1;
p.a_f2=50;
p.a_f3=3*3.8e-5;
# reaction norm of allocation on light; 0 recovers the height-only logistic
p.a_f4=0;  # shade delay
p.a_f5=0;  # shade cap
p.a_f6=0;  # return concavity; 0 is the linear return
# sensed-cue rule; a_f7 = a_f8 = a_f9 = 0 recovers the height-only logistic
p.a_f7=0;  # headroom response
p.a_f8=0;  # shade response, in (-1, 1)
p.a_f9=0;  # floor on the effective maturation height
p.a_f10=0.164795740984129;  # reference headroom: open-grown, default traits, 15.8 m
p.a_f11=0.0456816614091784;    # threshold marginal return (/yr) under the marginal-return rules
p.a_f12=0;      # allocation rule: 0 height with cues, 1 local return, 2 return with light gain
p.a_f13=0.25;   # scale of return (/yr) over which the marginal-return rules switch

# light interception
p.k_I=0.5;
