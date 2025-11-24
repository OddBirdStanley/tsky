#include <math.h>
#include <stdio.h>

#include "tmath.h"

Vec3 vnew(double x, double y, double z) {
	Vec3 v = {x, y, z};
	return v;
}

Vec3 vadd(Vec3 m, Vec3 n) {
	Vec3 v = {m.x + n.x, m.y + n.y, m.z + n.z};	
	return v;
}

Vec3 vmultc(Vec3 m, double c) {
	Vec3 v = {m.x * c, m.y * c, m.z * c};
	return v;
}

double vdot(Vec3 m, Vec3 n) {
	return m.x * n.x + m.y * n.y + m.z * n.z;
}

Vec3 vcross(Vec3 m, Vec3 n) {
	Vec3 v = {m.y * n.z - m.z * n.y, m.z * n.x - m.x * n.z, m.x * n.y - m.y * n.x};
	return v;
}

Vec3 vneg(Vec3 m) {
	Vec3 v = {-m.x, -m.y, -m.z};
	return v;
}

double vnorm(Vec3 m) {
	return sqrt(m.x * m.x + m.y * m.y + m.z * m.z);
}

void vprint(Vec3 m, FILE* fp) {
	fprintf(fp, "V3(%f, %f, %f)", m.x, m.y, m.z);
}

Quat qnew(double r, double i, double j, double k) {
	Quat q = {r, i, j, k};
	return q;
}

Quat qadd(Quat m, Quat n) {
	Quat q = {m.r + n.r, m.i + n.i, m.j + n.j, m.k + n.k};
	return q;
}

Quat qmultc(Quat m, double c) {
	Quat q = {m.r * c, m.i * c, m.j * c, m.k * c};
	return q;
}

Quat qmultq(Quat m, Quat n) {
	Quat q = {
		m.r * n.r - m.i * n.i - m.j * n.j - m.k * n.k,
		m.r * n.i + m.i * n.r + m.j * n.k - m.k * n.j,
		m.r * n.j - m.i * n.k + m.j * n.r + m.k * n.i,
		m.r * n.k + m.i * n.j - m.j * n.i + m.k * n.r
	};
	return q;
}

Quat qinv(Quat m) {
	double f = 1 / (m.r * m.r + m.i * m.i + m.j * m.j + m.k * m.k);
	Quat q = {m.r * f, -m.i * f, -m.j * f, -m.k * f};
	return q;
}

Quat qneg(Quat m) {
	Quat q = {-m.r, -m.i, -m.j, -m.k};
	return q;
}

void qprint(Quat m, FILE* fp) {
	fprintf(fp, "Q(%f, %f, %f, %f)", m.r, m.i, m.j, m.k);
}

Vec3 car2sph(Vec3 car) {
	double r = vnorm(car);
	double t = acos(car.z / r);
	double p = NAN;
	if(car.x != 0 || car.y != 0) p = acos(car.x / sqrt(car.x * car.x + car.y * car.y));
	if(p != NAN && car.y < 0) p = -p;
	Vec3 v = {r, t, p};
	return v;
}

Vec3 sph2car(Vec3 sph) {
	Vec3 v = {sph.x * sin(sph.y) * cos(sph.z), sph.x * sin(sph.y) * sin(sph.z), sph.x * cos(sph.y)};
	return v;
}

Quat rotq(Vec3 ax, double ang) {
	double s = sin(ang / 2) / vnorm(ax);
	Quat q = {cos(ang / 2), ax.x * s, ax.y * s, ax.z * s};
	return q;
}

Vec3 rotate(Quat rot, Vec3 v) {
	Quat p = {0, v.x, v.y, v.z};
	Quat r = qmultq(rot, qmultq(p, qinv(rot)));
	Vec3 vr = {r.i, r.j, r.k};
	return vr;
}

Vec3 rotate2(Vec3 ax, double ang, Vec3 v) {
	double s = sin(ang / 2) / vnorm(ax);
	Quat q = {cos(ang / 2), ax.x * s, ax.y * s, ax.z * s};
	Quat p = {0, v.x, v.y, v.z};
	Quat res = qmultq(q, qmultq(p, qinv(q)));
	Vec3 vres = {res.i, res.j, res.k};
	return vres;
}

int mat33inv(Vec3 c0, Vec3 c1, Vec3 c2, Vec3* i0, Vec3* i1, Vec3* i2) {
	double det = (
		c0.x * c1.y * c2.z + c1.x * c2.y * c0.z + c2.x * c0.y * c1.z -
		c2.x * c1.y * c0.z - c1.x * c0.y * c2.z - c0.x * c2.y * c1.z
	);
	if(det == 0) return -1;
	det = 1 / det;
	i0->x = det * (c1.y * c2.z - c2.y * c1.z);
	i0->y = det * (c2.y * c0.z - c0.y * c2.z);
	i0->z = det * (c0.y * c1.z - c1.y * c0.z);
	i1->x = det * (c2.x * c1.z - c1.x * c2.z);
	i1->y = det * (c0.x * c2.z - c2.x * c0.z);
	i1->z = det * (c1.x * c0.z - c0.x * c1.z);
	i2->x = det * (c1.x * c2.y - c2.x * c1.y);
	i2->y = det * (c2.x * c0.y - c0.x * c2.y);
	i2->z = det * (c0.x * c1.y - c1.x * c0.y);
	return 0;
}
