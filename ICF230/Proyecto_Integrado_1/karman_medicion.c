/**
# Von Kármán con medición de cantidades globales

Versión instrumentada de karman_diffusion.c, el código entregado por el curso
(no incluido), que a su vez adapta el ejemplo karman.c de Basilisk
(http://basilisk.fr, licencia GPL) agregando la difusión del trazador. Agrega un evento que calcula
las cantidades globales de la sección 2 del cuaderno dentro del volumen de control y las
escribe en global_D<D>_L<nivel>.dat.

No toca la física: el solver, la malla y las condiciones de borde son las
mismas del archivo original. */

#include "embed.h"
#include "navier-stokes/centered.h"
#include "tracer.h"
#include "diffusion.h"

scalar f[];
scalar * tracers = {f};
double Reynolds = 160.;
int maxlevel = 9;         // verificado convergido: subir a 10 mueve la disipacion 0.67%
face vector muv[];
double Dmol = 0.01;       // difusividad molecular. Se puede pasar por linea de comandos.
int hacer_videos = 0;     // 1 solo en la corrida del caso base
mgstats mgf;

/**
## Parámetros de la medición */

double XI = 1.0;          // cara de entrada del volumen de control (provisional)
double XL = 7.0;          // cara de salida. NO poner en X0+L0 = 7.5: interpolate()
                          // devuelve nodata justo en el borde del dominio, y ademas
                          // ahi rige la condicion de salida dc/dx = 0, de modo que se
                          // mediria la condicion de borde y no el flujo.
double DT_MEAS = 0.05;    // intervalo entre mediciones
double DT_DUMP = 2.0;     // intervalo de volcado de campos (solo caso base)
int hacer_volcado = 0;    // 1 para volcar campos; se activa por linea de comandos
double TFIN = 30.0;       // corrida completa (se extiende desde t = 15
                          // porque el llenado advectivo del VC se come la mitad
                          // de la ventana: el trazador llega a x=XL en t~8)
#define NSAMP 512         // puntos de muestreo en y para las integrales de línea
FILE * fp_glob = NULL;

int main (int argc, char * argv[])
{
  if (argc > 1) Dmol = atof (argv[1]);
  if (argc > 2) maxlevel = atoi (argv[2]);
  if (argc > 3) hacer_videos = atoi (argv[3]);
  if (argc > 4) hacer_volcado = atoi (argv[4]);

  L0 = 8. [1];
  origin (-0.5, -L0/2.);
  N = 512;
  mu = muv;

  char fname[128];
  sprintf (fname, "global_D%g_L%d.dat", Dmol, maxlevel);
  fp_glob = fopen (fname, "w");
  fprintf (fp_glob, "# D=%g  Pe=%g  XI=%g  XL=%g  maxlevel=%d\n",
           Dmol, (XL - XI)/Dmol, XI, XL, maxlevel);
  fprintf (fp_glob, "# t c_v c2_v g2_v adv_xi dif_xi var_xi adv_L dif_L var_L\n");

  display_control (Reynolds, 10, 1000);
  display_control (maxlevel, 6, 12);

  run();

  fclose (fp_glob);
}

double diameter = 0.125, U0 = 1.;

event properties (i++)
{
  foreach_face()
    muv.x[] = fm.x[]*diameter*U0/Reynolds;
}

u.n[left]  = dirichlet(U0);
p[left]    = neumann(0.);
pf[left]   = neumann(0.);
f[left]    = dirichlet(y < 0);

u.n[right] = neumann(0.);
p[right]   = dirichlet(0.);
pf[right]  = dirichlet(0.);
f[right]   = neumann(0.);
f[top]     = neumann(0.);
f[bottom]  = neumann(0.);

u.n[embed] = dirichlet(0.);
u.t[embed] = dirichlet(0.);
f[embed]   = neumann(0.);

event init (t = 0)
{
  solid (cs, fs, sqrt(sq(x) + sq(y)) - diameter/2.);
  foreach()
    u.x[] = cs[] ? U0 : 0.;
}

event tracer_diffusion (i++)
{
  face vector diffusivity[];
  scalar capacity[];
  foreach_face()
    diffusivity.x[] = Dmol*fm.x[];
  foreach()
    capacity[] = cm[];
  boundary ({diffusivity, capacity});
  mgf = diffusion (f, dt, diffusivity, theta = capacity);
}

/**
## Integrales de línea sobre una cara vertical

Muestrea NSAMP puntos uniformemente espaciados en y e integra con regla del
punto medio. El resultado se divide por L0 para obtener el promedio lateral
⟨·⟩_ℓ de la derivación. */

static void flujos_cara (double xp, double * adv, double * dif, double * advvar)
{
  double dy = L0/NSAMP;
  double h  = L0/(1 << maxlevel);
  double sa = 0., sd = 0., sv = 0.;

  for (int j = 0; j < NSAMP; j++) {
    double yj = Y0 + (j + 0.5)*dy;
    double cj = interpolate (f,   xp, yj);
    double uj = interpolate (u.x, xp, yj);
    if (cj == nodata || uj == nodata)
      continue;

    sa += uj*cj*dy;
    sv += uj*0.5*sq(cj)*dy;

    double cp = interpolate (f, xp + h, yj);
    double cm_ = interpolate (f, xp - h, yj);
    if (cp != nodata && cm_ != nodata)
      sd += (cp - cm_)/(2.*h)*dy;
  }

  *adv = sa/L0;
  *dif = sd/L0;
  *advvar = sv/L0;
}

/**
## Evento de medición

Integrales de volumen sobre Ω_c más las integrales de línea en las dos caras
verticales. Diez columnas por fila. */

event medicion (t = 0; t += DT_MEAS; t <= TFIN)
{
  double int_c = 0., int_c2 = 0., int_g2 = 0.;

  foreach(reduction(+:int_c) reduction(+:int_c2) reduction(+:int_g2))
    if (x >= XI && x <= XL) {
      double dvol = dv();
      int_c  += f[]*dvol;
      int_c2 += 0.5*sq(f[])*dvol;
      double fx = (f[1]   - f[-1]  )/(2.*Delta);
      double fy = (f[0,1] - f[0,-1])/(2.*Delta);
      int_g2 += (sq(fx) + sq(fy))*dvol;
    }

  int_c  /= L0;
  int_c2 /= L0;
  int_g2 /= L0;

  double a_xi, d_xi, v_xi, a_L, d_L, v_L;
  flujos_cara (XI, &a_xi, &d_xi, &v_xi);
  flujos_cara (XL, &a_L,  &d_L,  &v_L );

  fprintf (fp_glob, "%g %g %g %g %g %g %g %g %g %g\n",
           t, int_c, int_c2, int_g2, a_xi, d_xi, v_xi, a_L, d_L, v_L);
  fflush (fp_glob);
}

/**
## Volcado de campos sobre grilla uniforme

Para la ruta de analisis en Python. Escribe solo dentro del volumen de control
y solo los campos necesarios: concentracion y las dos componentes de velocidad.
Formato ASCII de output_field(), legible directo con numpy.loadtxt(). */

event volcado (t = 0; t += DT_DUMP; t <= TFIN)
{
  if (!hacer_volcado) return 0;

  char nombre[128];
  sprintf (nombre, "campo_t%05.1f.dat", t);
  FILE * fp = fopen (nombre, "w");
  output_field ({f, u.x, u.y}, fp, n = 256, linear = true,
                box = {{X0, Y0}, {X0 + L0, Y0 + L0}});
  fclose (fp);
}

event logfile (i++)
  fprintf (stderr, "%d %g %d %d\n", i, t, mgp.i, mgu.i);

event movies (i += 4; t <= TFIN)
{
  if (!hacer_videos) return 0;

  scalar omega[], m[];
  vorticity (u, omega);
  foreach()
    m[] = cs[] - 0.5;
  output_ppm (omega, file = "vort.mp4", box = {{-0.5,-0.5},{7.5,0.5}},
	      min = -10, max = 10, linear = true, mask = m);
  output_ppm (f, file = "f.mp4", box = {{-0.5,-0.5},{7.5,0.5}},
	      linear = false, min = 0, max = 1, mask = m);
}

event adapt (i++) {
  adapt_wavelet ({cs,u,f}, {1e-2,3e-2,3e-2,3e-2}, maxlevel, 4);
}
