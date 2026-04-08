#include "embed.h"
#include "navier-stokes/centered.h"
#define FILTERED
#include "three-phase_VM.h"
#include "curvature.h" // Curvature header file used for Adapt function

#define t_i  0.1
#define tmax 10.1
#define tsnap (1e-2)

// Error tolerance

#define fErr (1e-3)                 // error tolerance in VOF
#define K1Err (1e-3) 
#define K2Err (1e-3)                // error tolerance in Kappa (curvature of interface)
#define VelErr (1e-2)              // error tolerance in velocity
#define OmegaErr (1e-2)            // error tolerance in vorticity


// density

#define Rho1 1230
#define Rho2 1600
#define Rho3 1750 

// viscosity

#define Mu1 0.001
//#define Mu2 0.3
//#define Mu3 3.0

//////////

// domain
#define Ldomain 100                                 // length of the domain
#define den_loc 0.5

// boundary conditions

scalar f0[];


u.t[top]  = neumann(0);
uf.t[top]  = neumann(0);
u.n[top]  = dirichlet(0);

//u.t[right] = dirichlet(0);
//u.n[right] = dirichlet(0.);

//u.n[bottom]  = dirichlet(0);
//uf.n[bottom]  = dirichlet(0);
//u.t[bottom]  = dirichlet(0);

//u.n[embed] = neumann(0.);
//u.t[embed] = dirichlet(0.);

u.n[embed] = dirichlet(0.);
u.t[embed] = dirichlet(0.);
u.t[bottom] = dirichlet(0.);

//////////////////////////

#define MINlevel 10      // MINLEVEL for Adapt
#define MAXlevel 10      // MAXLEVEL for Adapt

double volref[1];     // Volref definition

double On = 4096;

/////////////////////////////

//int maxlevel = 8;
 
double frq = 1.0;

double Thickness = 0.001;
double Acc_x = 0*10;
double Acc_x_1 = 0.0;
double ang = 0;
double c1 = 0.0;
double ampl = 0.05;
double expo = 0.0;
double H = 0.0;
double ground_x = 0;

//double Depth = 1.99999999999999;
double Depth = 6.99999999999999;

double K = 0;


int main (int argc, char * argv[])
{
  
    L0=Ldomain;
    origin (0,0);
    DT = 0.001;
    //periodic(right);

    tauy1 = 0.0;  // yield stress of 3 fluids
    tauy2 = 0; // old 0.0
    tauy3 = 0; // old 0.21
    n1    = 1;   // Flow index of 3 fluids
    n2    = 0.5; // old 1
    n3    = 0.5;

    K = 2.5;
    
    rho1 = Rho1; mu1 = Mu1;
    rho2 = Rho2; mu2 = K*pow(2,n2-1);
    //rho2 = Rho2; mu2 = Mu2;
    //rho3 = Rho3; mu3 = Mu3;
    
    rho3 = Rho3; mu3 = K*pow(2,n3-1);

    c1 = rho1+rho2+rho3;
    Acc_x_1 = (rho2+rho3)*Acc_x/c1;

    ang = 15;
    
    H = tan(ang*3.14/180)*Ldomain/den_loc;
    
    ground_x = 10;
    
    //init_grid(1<<MINlevel);
    init_grid(On);

    mumax = 5000*mu3;

    
    run();

    
   
}

face vector av[]; // Acceleration vector substitute

event init (t = 0) {

  // refine(y<3*den_loc && level <9);
  
  vertex scalar phi[];
  foreach_vertex() { 
    // phi[] = -y+Depth;
     
    // phi[] =  y-(H*den_loc/Ldomain/2)*((Ldomain/2)-x)- 1e-3;
    // phi[] =  y-(H*den_loc/Ldomain/2)*((Ldomain/2)-x)- 1e-3-(x<ground_x ? 1:0)*0.5*cos((3.14/ground_x)*x-3.14/2); // option #1
    
     phi[] =  y-(H*den_loc/Ldomain/2)*((Ldomain/2)-x)- 1e-3+(x<ground_x ? 1:0)*0.5*cos((3.14/ground_x)*x-3.14/2); // option #2

    //phi[] =  y;
    // phi[] = (y-0.5*exp(-0.5*(x)*(x) - 1e-3))*(y<den_loc)+(-y+Depth)*(y>=den_loc);
    // phi[] = (y-5*tan(den_loc/Ldomain)*(Ldomain-x))*(y<den_loc)+(-y+Depth);
   }
    boundary ({phi});
   fractions (phi, cs, fs);  

	  foreach() {
		  if ( y-(H*den_loc/Ldomain/2)*(Ldomain/2-x)> 0 ) {                                                    // This is for three phase density initial condition
		     f1[] = cs[] ? 0.:0;
		     // f1[] = 0.;
		     // f2[] = 0.;
		     f2[] = cs[] ? 0.:0;
		  }
		  if ( y-(H*den_loc/Ldomain/2)*(Ldomain/2-x)>= den_loc ) { 
		    f1[] = cs[] ? 1.:0;
		    // f1[] = 1.;
		    // f2[] = 1.;
		    f2[] =cs[]  ?1.:0;
		  }
		  if (y-(H*den_loc/Ldomain/2)*(Ldomain/2-x) >= 2*den_loc)   {                                                    // This is for three phase density initial condition
		    f1[] = cs[] ? 1.:0; 
		    //f1[] = 1.;
		    //f2[] = 0.;
		    f2[] = cs[] ? 0.:0;
		  }
              
		  //u.x[] = 0.0 + noise()*1e-2*0; //% 0*Amp*noise(); // This is velocity initial condition
		  u.x[] = 0.0 + ampl*sin(2*pi*frq*x)*((fabs(y-den_loc) < Thickness)||(fabs(y-den_loc*2)<Thickness)); // old
		  // u.x[] = 0.0 + ampl*sin(2*pi*frq*x)*(fabs(y-den_loc) < Thickness);
		  u.y[] =  0.0;
	  } while (adapt_wavelet ({f1, f2}, (double[]){fErr, fErr}, MAXlevel).nf); 
	  boundary ({f1,f2,u.x}); 

	  a = av;
	  volref[0] = statsf(f1).sum;
}



////////////////////////////////////////////

// Gravity

event acceleration (i++) {
  foreach_face(y){
     
    av.y[] = -10;
  }
  foreach_face(x){
    if (y<2*den_loc) {
      av.x[] =Acc_x_1*(1+tanh((y-den_loc)/Thickness))/2;}
    else
      {
      av.x[] = Acc_x_1+(Acc_x-Acc_x_1)*(1+tanh((y-2*den_loc)/Thickness))/2;
	    }
	   
	      //av.x[]  =Acc_x*(1+tanh( (y-den_loc)/Thickness) )/2.0;
           }


}



//////////////////////////////////////////////

// Adapt function


event adapt (i++) {
  scalar KAPPA1[], KAPPA2[], omega[];
  vorticity (u, omega);
  boundary ((scalar *){omega});
  curvature(f1, KAPPA1);
  curvature(f2, KAPPA2);
  adapt_wavelet ((scalar*){cs,f1, f2, u.x, u.y, KAPPA1, KAPPA2, omega},
		 (double[]){fErr,fErr, fErr, VelErr, VelErr, K1Err, K2Err, OmegaErr},
      maxlevel = MAXlevel, minlevel = MINlevel); 

}


/////////////////////////////////

// Outputs
 

// event interpolating_results  (t += t_i;t <= tmax) { 

 
//  char nameOut[80];
  
//  sprintf (nameOut, "Results5/test%5.4f.txt",t);
// FILE * fp = fopen (nameOut, "w");

//  output_field ({u,mu,rho,av,cs}, fp, On,box = {{0,0},{Ldomain,H*den_loc+2*den_loc+0.2}});

//  fclose (fp);

//}

/////////////////////////////////

event logWriting (i++) {

   double ke = 0.;
  foreach (reduction(+:ke)){
    ke +=cs[]?  0.5*sq(Delta)*(sq(u.x[]) + sq(u.y[]))*rho(f1[],f2[]):0;
  }
  double vd = 0.;
  foreach (reduction(+:vd)){
      foreach_dimension() {
double muT = 1e-3;
 vd +=cs[]? sq(Delta)*( sq( (u.x[1,0]-u.x[-1,0])/(2*Delta) ) + sq( (u.x[]-u.x[0,-1])/(Delta) )  )*muT:0;
    }
}
  double pt = 0.;
  foreach (reduction(+:pt)){
    pt += cs[]? sq(Delta)*(u.y[]*av.y[])*rho(f1[],f2[]):0;
  } 
  double sou = 0.;
  foreach (reduction(+:sou)){
    sou += cs[]? sq(Delta)*(u.x[]*av.x[])*rho(f1[],f2[]):0;
  } 
  static FILE * fp;
  if (i == 0) {

    FILE *fp1 = fopen ("Results5/para.txt", "w");
    fprintf(fp1,"Acc_x = %g\n Rho1 = %g\n Rho2 = %g\n Rho3 = %g\n Mu1 = %g\n Mu2 = %g\n Mu3 = %g\n tauy1 = %g\n tauy2 = %g\n tauy3 = %g\n n1 = %g\n n2 = %g\n n3 = %g\n Total Layer Thickness = %g\n Kappa = %g\n Angle = %g\n",Acc_x,rho1,rho2,rho3,mu1,mu2,mu3,tauy1,tauy2,tauy3,n1,n2,n3,2*den_loc,K,ang);
    fclose(fp1);
    
    FILE *fp2 = fopen ("Results5/flow_index.txt", "w");
     fprintf(fp2,"%g %g %g\n",n1,n2,n3);
    fclose(fp2);
    
    fprintf (ferr, "i dt t ke\n");
    fp = fopen ("Results5/log", "w");
    fprintf (fp, "i dt t ke\n");
    fprintf (fp, "%d %g %g %g\n", i, dt, t, ke);
    fclose(fp);
  } else {
    fp = fopen ("Results5/log", "a");
    fprintf (fp, "%d %g %g %g %g %g\n", i, dt, t, ke, statsf(f1).sum - volref[0], volref[0]);
    fclose(fp);
    fp = fopen ("Results5/error", "a");
    fprintf (fp, "%g %g %g %g %g\n", dt, ke, pt, vd, sou);
    fclose(fp);
  }
  fprintf (ferr, "%g %g %g %g\n",dt, i, t, ke);
  } 

/////////////////////////////////

 
event perfs (i += 1) {
  static FILE * fp = fopen ("Results5/perfs", "w");
  if (i == 0)
    fprintf (fp,
	     "t dt mgp.i mgp.nrelax mgpf.i mgpf.nrelax mgu.i mgu.nrelax "
	     "grid->tn perf.t perf.speed npe\n");
  fprintf (fp, "%g %g %d %d %d %d %d %d %ld %g %g %d\n", 
	   t, dt, mgp.i, mgp.nrelax, mgpf.i, mgpf.nrelax, mgu.i, mgu.nrelax,
	   grid->tn, perf.t, perf.speed, npe());
  fflush (fp);
}



////////////////////////////////////////////

 event snapshots  (t += t_i;t <= tmax) { 
    
   //  char namepic[80];
   //   sprintf (namepic, "Results6/fullSnap%5.4f.png",t);

   //  output_ppm (rho, n=8192, file = namepic, box = {{0,0},{Ldomain,1.98}},
   //		      linear = true, map = jet);

    char namepic1[80];
       sprintf (namepic1, "Results5/Snap%5.4f.png",t);

       output_ppm (rho, min = 1000, max = 1700, n=4096, file = namepic1, box = {{0,0},{Ldomain,H*den_loc+2*den_loc+0.2}},
    		      linear = true, map = jet);

    //  char namepic2[80];
    //   sprintf (namepic2, "Results4/short1Snap%5.4f.png",t);

    // output_ppm (rho, n=8192, file = namepic2, box = {{20,0},{30,0.6}},
    //	      linear = true, map = jet);

    //   char namepic3[80];
    //   sprintf (namepic3, "Results4/short2Snap%5.4f.png",t);

    //   output_ppm (rho, n=8192, file = namepic3, box = {{20,0},{25,0.6}},
    //	      linear = true, map = jet);
    // char namepic4[80];
    //    sprintf (namepic4, "Results4/short3Snap%5.4f.png",t);

    //  output_ppm (rho, n=8192, file = namepic4, box = {{20,0},{22,0.6}},
    //		      linear = true, map = jet);
    
  }
    
event log1 (i++) {
  printf ("i = %d t = %g\n", i, t);
 
}
//event movies (i++; t <= tmax){
  
    
    //output_ppm (rho, n=2048, file = "Results2/basilisk_2m.mp4", box = {{0,0},{2,1.98}},
				  //    linear = true, spread = 3, map = gray);
    
    
    
    
//}


event stat  (t += t_i;t <= tmax) { 

 
  char nameOut[80];
  
  sprintf (nameOut, "Results5/avg%5.4f.txt",t);
  FILE * fp = fopen (nameOut, "w");

  fprintf (fp, "#1:h 2:mean_u 3:mean_mu 4:mean_rho 5:mean_av \n");
 

   scalar u_filt[];
   scalar mu_filt[];
   scalar rho_filt[];
   scalar av_filt[];
   
   double h = 0.;
   double dh = 0.05;

    while (h <= H*den_loc+2*den_loc+0.2) {
   
      foreach() {

      if (cs[] == 0.){
	
	u_filt [] = nodata;
	
	mu_filt [] = nodata;

	rho_filt [] =  nodata;

	av_filt [] = nodata;

	
	
      }
      
      else {

	u_filt [] = fabs(y-h) <= 0.05 ? u.x[]: nodata;
	mu_filt [] = fabs(y-h) <= 0.05 ? mu.x[]: nodata;
	rho_filt [] = fabs(y-h) <= 0.05 ? rhov[]: nodata;
	av_filt [] = fabs(y-h) <= 0.05 ? av.x[]: nodata;
	  // fprintf (fp, "%g %g %g\n", x,y, rho_avg);

	  }
     
    }     

      stats s1 = statsf(u_filt);
      stats s2 = statsf(mu_filt);
      stats s3 = statsf(rho_filt);
      stats s4 = statsf (av_filt);
      
   	// norm n = normf (rho_avg);

      fprintf (fp, "%g  %g %g %g %g\n" ,h, s1.sum/s1.volume, s2.sum/s2.volume,s3.sum/s3.volume,s4.sum/s4.volume);
    
    h = h+dh;

    }
    
       
  fclose (fp);

}
    
