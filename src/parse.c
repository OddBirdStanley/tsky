#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "astro.h"
#include "parse.h"
#include "util.h"

size_t getline_size;

int parse_simbad(FILE* fp, Star* star, FILE* debug) {
	char* line = NULL;
	ssize_t len = getline(&line, &getline_size, fp);
	if(len == -1) {
		if(line) free(line);
		return -1;
	}

	int idx = 0;
	while(line[idx++] != '\t');
	int last = idx;
	
	while(line[idx++] != '\t');
	star->name = (char*)calloc(idx - last, sizeof(char));
	strncpy(star->name, line+last, idx - last - 1);
	last = idx;
	
	while(line[idx++] != '\t');
	star->name2 = (char*)calloc(idx - last, sizeof(char));
	strncpy(star->name2, line+last, idx - last - 1);
	last = idx;

	while(line[idx++] != '\t');
	if(idx - last - 1 > 0) {
		star->name3 = (char*)calloc(idx - last, sizeof(char));
		strncpy(star->name3, line+last, idx - last - 1);
	}
	last = idx;

	while(line[idx++] != '\t');
	char* coords = (char*)calloc(idx - last, sizeof(char));
	strncpy(coords, line+last, idx - last - 1);
	get_star_coords(coords, &(star->ra), &(star->dc));
	free(coords);
	last = idx;

	while(line[idx++] != '\t');
	last = idx;

	while(line[idx++] != '\t');
	char* num = (char*)calloc(idx - last, sizeof(char));
	strncpy(num, line+last, idx - last - 1);
	if(num[0] == '~') {
		free(num);
		star_free(star);
		free(line);
		return -2;
	}
	star->vmag = strtod(num, NULL);
	free(num);
	last = idx;

	while(line[idx++] != '\t');
	last = idx;
	while(line[idx++] != '\t');
	last = idx;
	while(line[idx++] != '\t');
	last = idx;

	star->type = STAR_TYPE_UNKNOWN;
	if(line[idx] == 'M') star->type = STAR_TYPE_M;
	else if(line[idx] == 'K') star->type = STAR_TYPE_K;
	else if(line[idx] == 'G') star->type = STAR_TYPE_G;
	else if(line[idx] == 'F') star->type = STAR_TYPE_F;
	else if(line[idx] == 'A') star->type = STAR_TYPE_A;
	else if(line[idx] == 'B') star->type = STAR_TYPE_B;
	else if(line[idx] == 'O') star->type = STAR_TYPE_O;
	
	free(line);
	return 0;
}

int parse_track(FILE* fp, Track* track, Star* stars, int star_count, FILE* debug) {
	char* line0 = NULL;
	char* line1 = NULL;
	char* line2 = NULL;
	ssize_t l0, l1, l2;
	int exit_status = 0;

	l0 = getline(&line0, &getline_size, fp);
	l1 = getline(&line1, &getline_size, fp);
	l2 = getline(&line2, &getline_size, fp);
	if(l0 == -1 || l1 == -1 || l2 == -1) {
		exit_status = -1;
		goto parse_track_end;
	}
	if(l0 <= 1) {
		if(debug) fprintf(debug, "Track parse error: undefined name\n");
		exit_status = -2;
		goto parse_track_end;
	}
	if(l1 <= 1 || l2 <= 1) {
		if(debug) fprintf(debug, "Track parse error: missing data for %s", line0);
		exit_status = -2;
		goto parse_track_end;
	}

	int s1 = 1, s2 = 1;
	for(int i = 0; i < l1; ++i) if(line1[i] == ',') ++s1;
	for(int i = 0; i < l2; ++i) if(line2[i] == ',') ++s2;
	if(s1 != s2) {
		if(debug) fprintf(debug, "Track parse error: mismatched data for %s", line0);
		exit_status = -2;
		goto parse_track_end;
	}

	char* t_name = (char*)calloc(l0, sizeof(char));
	strncpy(t_name, line0, l0 - 1);
	track_init(track, t_name, s1);

	int i = 0, j = 0;
	Vec3 sum = vnew(0, 0, 0);
	for(int k = 0; k < s1; ++k) {
		int i2 = i, j2 = j;
		while(line1[i2] != ',' && line1[i2] != '\n' && line1[i2] != '\0') ++i2;
		while(line2[j2] != ',' && line2[j2] != '\n' && line2[j2] != '\0') ++j2;

		char* n1 = (char*)calloc(i2 - i + 1, sizeof(char)); 
		char* n2 = (char*)calloc(j2 - j + 1, sizeof(char)); 
		strncpy(n1, line1+i, i2 - i);
		strncpy(n2, line2+j, j2 - j);
		Star* p1 = NULL;
		Star* p2 = NULL;
		for(int u = 0; u < star_count; ++u) {
			if(any_case_match(star_preferred_name(stars+u), n1)) {
				p1 = stars+u;
				break;
			}
		} 
		for(int u = 0; u < star_count; ++u) {
			if(any_case_match(star_preferred_name(stars+u), n2)) {
				p2 = stars+u;
				break;
			}
		}
		if(!p1 || !p2 || p1 == p2) {
			if(debug) {
				if(!p1) fprintf(debug, "Track parse error: unknown star %s\n", n1);
				else if(!p2) fprintf(debug, "Track parse error: unknown star %s\n", n2);
				else fprintf(debug, "Track parse error: endpoints are the same star %s\n", n1);
			}
			free(n1);
			free(n2);
			track_free(track);
			exit_status = -2;
			goto parse_track_end;
		}

		track->from[k] = p1;
		track->to[k] = p2;
		sum = vadd(sum, p1->car);
		sum = vadd(sum, p2->car);
		
		free(n1);
		free(n2);
		i = i2 + 1;
		j = j2 + 1;
	}
	track->center = sum;

parse_track_end:
	if(line0) free(line0);
	if(line1) free(line1);
	if(line2) free(line2);
	return exit_status;
}
