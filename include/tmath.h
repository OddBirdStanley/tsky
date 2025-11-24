typedef struct {
	double x;
	double y;
	double z;
} Vec3;

typedef struct {
	double r;
	double i;
	double j;
	double k;
} Quat;

Vec3 vnew(double x, double y, double z);
Vec3 vadd(Vec3 m, Vec3 n);
Vec3 vmultc(Vec3 m, double c);
double vdot(Vec3 m, Vec3 n);
Vec3 vcross(Vec3 m, Vec3 n);
Vec3 vneg(Vec3 m);
double vnorm(Vec3 m);
void vprint(Vec3 m, FILE* fp);

Quat qnew(double r, double i, double j, double k);
Quat qadd(Quat m, Quat n);
Quat qmultc(Quat m, double c);
Quat qmultq(Quat m, Quat n);
Quat qinv(Quat m);
Quat qneg(Quat m);
void qprint(Quat m, FILE* fp);

Vec3 car2sph(Vec3 car);
Vec3 sph2car(Vec3 sph);
Quat rotq(Vec3 ax, double ang);
Vec3 rotate(Quat rot, Vec3 v);
Vec3 rotate2(Vec3 ax, double ang, Vec3 v);
int mat33inv(Vec3 c0, Vec3 c1, Vec3 c2, Vec3* i0, Vec3* i1, Vec3* i2);
