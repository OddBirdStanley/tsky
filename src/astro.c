#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "astro.h"

int star_comp(const void* a, const void* b) {
	return ((const Star*)a)->vmag - ((const Star*)b)->vmag;
}

void star_free(Star* s) {
	if(s->name) {
		free(s->name);
		s->name = NULL;
	}
	if(s->name2) {
		free(s->name2);
		s->name2 = NULL;
	}
	if(s->name3) {
		free(s->name3);
		s->name3 = NULL;
	}
}

void star_print(Star* s, FILE* fp) {
	fprintf(fp, "Star(%s, %s, %s, %f, %f, %d, %f)", s->name, s->name2, s->name3, s->ra, s->dc, s->type, s->vmag);
}

void star_compute(Star* s, double radius) {
	Vec3 vs = {radius, M_PI / 2 - s->dc, s->ra};
	Vec3 vc = sph2car(vs);
	s->sph = vs;
	s->car = vc;
}

char* star_preferred_name(Star* s) {
	if(s->name3) return s->name3;
	return s->name2;
}

void car2star(Vec3 car, char str[STAR_COORDS_SIZE]) {
	// xxh xxm xx.xxxxs +xx xx' xx.xxxx"
	Vec3 sph = car2sph(car);
	double ra = sph.z;
	double dc = M_PI / 2 - sph.y;
	int sign = 1;
	if(dc < 0) {
		sign = -1;
		dc = -dc;
	}
	int pole_flag = 0;
	if(isnan(ra)) pole_flag = 1;
	if(ra < 0) ra = 2 * M_PI + ra;

	int a = ra * 12 / M_PI;
	ra -= (double)a * M_PI / 12;
	int b = ra * 720 / M_PI;
	ra -= (double)b * M_PI / 720;
	ra = ra * 43200 / M_PI;
	int c = dc * 180 / M_PI;
	dc -= (double)c * M_PI / 180;
	int d = dc * 10800 / M_PI;
	dc -= (double)d * M_PI / 10800;
	dc = dc * 648000 / M_PI;

	if(pole_flag) {
		for(int i = 0; i < 13; ++i) str[i] = ' ';
		str[13] = 'N';
		str[14] = 'A';
		str[15] = 'N';
	}else {
		sprintf(str, "%2d", a);
		str[2] = 'h';
		str[3] = ' ';
		sprintf(str+4, "%2d", b);
		str[6] = 'm';
		str[7] = ' ';
		sprintf(str+8, "%7.4f", ra);
		str[15] = 's';
	}

	str[16] = ' ';
	if(sign == 1) str[17] = '+';
	else str[17] = '-';
	sprintf(str+18, "%2d", c);
	str[20] = ' ';
	sprintf(str+21, "%2d", d);
	str[23] = '\'';
	str[24] = ' ';
	sprintf(str+25, "%7.4f", dc);
	str[32] = '"';
	str[33] = '\0';
}

void get_star_coords(char* str, double* ra, double* dc) {
	double a, b, c, d, e, f;
	a = strtod(str, &str);
	b = strtod(str, &str);
	c = strtod(str, &str);
	d = strtod(str, &str);
	e = strtod(str, &str);
	f = strtod(str, &str);
	*ra = 2 * M_PI * (a / 24 + b / 1440 + c / 86400);
	*dc = M_PI * (d / 180 + e / 10800 + f / 648000);
}

void track_init(Track* t, char* name, int size) {
	t->name = name;
	t->size = size;
	t->from = (Star**)calloc(size, sizeof(Star*));
	t->to = (Star**)calloc(size, sizeof(Star*));
}

void track_free(Track* t) {
	if(t->name) free(t->name);
	if(t->from) free(t->from);
	if(t->to) free(t->to);	
}
