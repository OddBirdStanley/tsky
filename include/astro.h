#include "tmath.h"

#define STAR_TYPE_UNKNOWN -1
#define STAR_TYPE_M 10
#define STAR_TYPE_K 11
#define STAR_TYPE_G 12
#define STAR_TYPE_F 13
#define STAR_TYPE_A 14
#define STAR_TYPE_B 15
#define STAR_TYPE_O 16

#define STAR_COORDS_SIZE 34
#define CONSTEL_BOUND_SIZE_LIMIT 200

typedef struct {
	char* name;
	char* nameg;
	char* abb;
	int bound_size;
	double bounds[CONSTEL_BOUND_SIZE_LIMIT];
	double in_ra;
	double in_dc;
} Constel;

typedef struct {
	char* name;
	char* name2;
	char* name3;
	double ra;
	double dc;
	int type;
	double vmag;
	Vec3 sph;
	Vec3 car;
} Star;

typedef struct {
	char* name;
	int size;
	Vec3 center;
	Star** from;
	Star** to;
} Track;

int star_comp(const void* a, const void* b);
void star_free(Star* s);
void star_print(Star* s, FILE* fp);
void star_compute(Star* s, double radius);
char* star_preferred_name(Star* s);

void car2star(Vec3 car, char str[STAR_COORDS_SIZE]);
void get_star_coords(char* str, double* ra, double* dc);

void track_init(Track* t, char* name, int size);
void track_free(Track* t);
