#include "tsky.h"

char* stars_file = "stars.csv";
char* tracks_file = "tracks.csv";
char* debug_file = NULL;
FILE* debug_fp = NULL;
int star_compute_limit = 10000;
double step_ang = DEFAULT_STEP_ANG;
Star stars[10000];
Track tracks[100];
WINDOW* win = NULL;

void vp_init(Viewport* vp, int l, int c, Vec3 vx, Vec3 vy, Vec3 vz) {
	--l; // last row reserved for UI (info bar)
	vp->vx = vx;
	vp->vy = vy;
	vp->vz = vz;
	vp->x_size = c;
	vp->y_size = l;
	vp->x_min = -c / 2;
	vp->x_max = c / 2;
	vp->y_min = -l / 2;
	vp->y_max = l / 2;
	if(c % 2 == 0) --vp->x_max;
	if(l % 2 == 0) --vp->y_max;
	vp->pixels = (Star**)calloc(l * c, sizeof(Star*));
	vp->zoom = 0;
	vp->star_focus = NULL;
	vp->active_track = -1;
	vp->active_constel = -1;
	vp->auto_hl = 0;
	vp->view_constel = -1;
	vp->spin = 0;
	vp->info_bar = 1;
}

void vp_resize(Viewport* vp, int l, int c) {
	if(vp->info_bar) --l;
	free(vp->pixels);
	vp->x_size = c;
	vp->y_size = l;
	vp->x_min = -c / 2;
	vp->x_max = c / 2;
	vp->y_min = -l / 2;
	vp->y_max = l / 2;
	if(c % 2 == 0) --vp->x_max;
	if(l % 2 == 0) --vp->y_max;
	vp->pixels = (Star**)calloc(l * c, sizeof(Star*));
}

void vp_reset_pixels(Viewport* vp) {
	memset(vp->pixels, 0, vp->x_size * vp->y_size * sizeof(Star*) / sizeof(unsigned char));
}

void vp_free(Viewport* vp) {
	free(vp->pixels);
}

void update_basis(Viewport* vp) {
	mat33inv(vp->vx, vp->vy, vp->vz, &vp->bx, &vp->by, &vp->bz);
}

Vec3 conv_basis(Viewport* vp, Vec3 v) {
	Vec3 vb = {
		v.x * vp->bx.x + v.y * vp->by.x + v.z * vp->bz.x,
		v.x * vp->bx.y + v.y * vp->by.y + v.z * vp->bz.y,
		v.x * vp->bx.z + v.y * vp->by.z + v.z * vp->bz.z
	};
	return vb;
}

int get_screen_pos(Viewport* vp, Vec3 car, double* sx, double* sy) {
	Vec3 vb = conv_basis(vp, car);
	if(vb.z <= 0) return -1;
	vb.x /= vb.z;
	vb.y /= vb.z;
	int ix = vb.x, iy = vb.y;
	if(ix > vp->x_max || ix < vp->x_min || iy > vp->y_max || iy < vp->y_min) return -1;
	*sx = vb.x;
	*sy = vb.y;
	return 0;
}

int tolerance(double x) {
	const double err = 1e-7;
	if(x < err && x > -err) return 1;
	return 0;
}
int constel_contains(int index, Vec3 view) {
	view = vmultc(view, 1 / vnorm(view));
	int count = 0;
	Constel c = CONSTELS[index];
	Vec3 interior = sph2car(vnew(1, M_PI / 2 - c.in_dc, c.in_ra));
	for(int i = 2; i < c.bound_size; i += 2) {
		Vec3 e1 = sph2car(vnew(1, M_PI / 2 - c.bounds[i - 1], c.bounds[i - 2]));
		Vec3 e2 = sph2car(vnew(1, M_PI / 2 - c.bounds[i + 1], c.bounds[i]));
		Vec3 normal = vcross(vcross(e1, e2), vcross(view, interior));
		normal = vmultc(normal, 1 / vnorm(normal));
		if(tolerance(acos(vdot(e1, e2)) - acos(vdot(e1, normal)) - acos(vdot(e2, normal))) && tolerance(acos(vdot(view, interior)) - acos(vdot(view, normal)) - acos(vdot(interior, normal))) && !tolerance(acos(vdot(e2, normal)))) {
			++count;
			continue;
		}
		normal = vmultc(normal, -1);
		if(tolerance(acos(vdot(e1, e2)) - acos(vdot(e1, normal)) - acos(vdot(e2, normal))) && tolerance(acos(vdot(view, interior)) - acos(vdot(view, normal)) - acos(vdot(interior, normal))) && !tolerance(acos(vdot(e2, normal)))) ++count;
	}
	return 1 - count % 2;
}

void aim_at(Viewport* vp, Vec3 dst) {
	Quat r = rotq(vadd(vmultc(vp->vz, 1 / vnorm(vp->vz)), vmultc(dst, 1 / vnorm(dst))), M_PI);
	vp->vx = rotate(r, vp->vx);
	vp->vy = rotate(r, vp->vy);
	vp->vz = rotate(r, vp->vz);
}

void tsky_geodesic(WINDOW* win, Viewport* vp, Vec3 sph1, Vec3 sph2, int steps) {
	Vec3 car1 = sph2car(sph1), car2 = sph2car(sph2);
	double ang = acos(vdot(car1, car2) / (R * R)), k = sin(ang);
	for(double i = 0; i < steps; ++i) {
		Vec3 lerp = vadd(
			vmultc(car1, sin((1 - i / steps) * ang) / k),
			vmultc(car2, sin((i / steps) * ang) / k)
		);
		double _x, _y;
		int visible = get_screen_pos(vp, lerp, &_x, &_y);
		if(visible == -1) continue;
		int sx = _x, sy = _y;
		mvwprintw(win, sy + vp->y_size / 2, sx + vp->x_size / 2, "#");
	}
}

int tsky_draw_label(WINDOW* win, Viewport* vp, int y, int x, char* str) {
	if(x > vp->x_size - (int)strlen(str) || y >= vp->y_size - 1) return -1;
	attron(COLOR_PAIR(STAR_LABEL));
	mvwprintw(win, y + 1, x, "%s", str);
	attroff(COLOR_PAIR(STAR_LABEL));
	return 0;
}

void tsky_draw_info_bar(WINDOW* win, Viewport* vp, int decorate) {
	attron(COLOR_PAIR(INFO_BAR));
	for(int i = 0; i < vp->x_size; ++i) mvwprintw(win, vp->y_size, i, " ");
	if(decorate) {
		attroff(COLOR_PAIR(INFO_BAR));
		attron(A_BOLD | COLOR_PAIR(INFO_BAR));
		mvwprintw(win, vp->y_size, vp->x_size - 4, "TSKY");
		attroff(A_BOLD | COLOR_PAIR(INFO_BAR));
		attron(COLOR_PAIR(INFO_BAR));
		char coords[STAR_COORDS_SIZE + 100];
		car2star(vp->vz, coords);
		int i = 33;
		i += sprintf(coords+i, " zoom=%d", vp->zoom);	
		if(vp->auto_hl && vp->view_constel >= 0) i += sprintf(coords+i, " %s", CONSTELS[vp->view_constel].name);
		else if(vp->active_constel >= 0) i += sprintf(coords+i, " %s", CONSTELS[vp->active_constel].name);
		if(vp->auto_hl && vp->view_constel >= 0) i += sprintf(coords+i, " AUTO");
		if(vp->spin) i += sprintf(coords+i, " SPIN");
		// angle span
		Vec3 view_x1 = vadd(vp->vz, vmultc(vp->vx, vp->x_max)), view_x2 = vadd(vp->vz, vmultc(vp->vx, vp->x_min)),
			view_y1 = vadd(vp->vz, vmultc(vp->vy, vp->y_max)), view_y2 = vadd(vp->vz, vmultc(vp->vy, vp->y_min));
		double span_x = acos(vdot(view_x1, view_x2) / (vnorm(view_x1) * vnorm(view_x2))) * 180 / M_PI, span_y = acos(vdot(view_y1, view_y2) / (vnorm(view_y1) * vnorm(view_y2))) * 180 / M_PI;
		if(debug_fp) i += sprintf(coords+i, " H=%.6f V=%.6f", span_x, span_y);
		// angle span end 
		mvwprintw(win, vp->y_size, 0, "%s", coords);
	}
	attroff(COLOR_PAIR(INFO_BAR));
}

void tsky_draw(WINDOW* win, Viewport* vp) {
	long long start = timems();
	werase(win);
	update_basis(vp);
	vp_reset_pixels(vp);

	if(vp->auto_hl) {
		vp->view_constel = -1;
		for(int i = 0; i < CONSTEL_COUNT; ++i) {
			if(constel_contains(i, vp->vz)) {
				vp->view_constel = i;
				break;
			}
		}
		if(vp->view_constel >= 0) {
			attron(COLOR_PAIR(BOUND));
			int s = CONSTELS[vp->view_constel].bound_size;
			double* b = CONSTELS[vp->view_constel].bounds;
			for(int i = 2; i < s; i += 2) {
				Vec3 sph1 = {R, M_PI / 2 - b[i - 1], b[i - 2]};
				Vec3 sph2 = {R, M_PI / 2 - b[i + 1], b[i]};
				tsky_geodesic(win, vp, sph1, sph2, 50);
			}
			attroff(COLOR_PAIR(BOUND));	
		}
	}else {
		if(vp->active_track >= 0) {
			attron(COLOR_PAIR(TRACK));
			Track t = tracks[vp->active_track];
			for(int i = 0; i < t.size; ++i) {
				tsky_geodesic(win, vp, t.from[i]->sph, t.to[i]->sph, 50);
			}
			attroff(COLOR_PAIR(TRACK));
		}
		if(vp->active_constel >= 0) {
			attron(COLOR_PAIR(BOUND));
			int s = CONSTELS[vp->active_constel].bound_size;
			double* b = CONSTELS[vp->active_constel].bounds;
			for(int i = 2; i < s; i += 2) {
				Vec3 sph1 = {R, M_PI / 2 - b[i - 1], b[i - 2]};
				Vec3 sph2 = {R, M_PI / 2 - b[i + 1], b[i]};
				tsky_geodesic(win, vp, sph1, sph2, 50);
			}
			attroff(COLOR_PAIR(BOUND));
		}
	}

	int drew_count = 0;
	int star_focus_x = -1, star_focus_y = -1;
	for(int i = 0; i < star_compute_limit; ++i) {
		Star st = stars[i];
		double _x, _y;
		int visible = get_screen_pos(vp, st.car, &_x, &_y);
		if(visible == -1) continue;
		int sx = _x + vp->x_size / 2, sy = _y + vp->y_size / 2;
		if(vp->pixels[sx + sy * vp->x_size] != NULL) continue;
		if(stars+i == vp->star_focus) {
			star_focus_x = sx;
			star_focus_y = sy;
		}
		vp->pixels[sx + sy * vp->x_size] = stars+i;

		short style = -1;
		char icon = '*';
		if(st.type != -1) style = COLOR_PAIR(st.type);
		if(st.vmag < 4) {
			style |= A_BOLD;
		}else if(st.vmag > 6) {
			icon = '.';
		}
		if(style != -1) attron(style);
		mvwprintw(win, sy, sx, "%c", icon);
		if(style != -1) attroff(style);

		++drew_count;
	}

	if(star_focus_x != -1) {
		if(tsky_draw_label(win, vp, star_focus_y, star_focus_x, star_preferred_name(vp->star_focus)) != 0) {
			star_focus_x = star_focus_y = -1;
		}
	}
	if(star_focus_x == -1) vp->star_focus = NULL;
	tsky_draw_info_bar(win, vp, 1);
	long long end = timems();
	if(debug_fp) fprintf(debug_fp, "draw routine %lldus %d/%d\n", end - start, drew_count, star_compute_limit);
}

// Constellation prompt window
struct {
	int x;
	int y;
	int width;
	int height;
	int row_pos;
	int curse_pos;
} cstlp;

void tsky_draw_cstlp(WINDOW* win) {
	attron(COLOR_PAIR(INFO_BAR));
	for(int i = 0; i < cstlp.width; ++i) mvwprintw(win, cstlp.y, cstlp.x + i, " ");
	for(int i = 0; i < cstlp.width; ++i) mvwprintw(win, cstlp.y + cstlp.height - 1, cstlp.x + i, " ");
	for(int i = 0; i < cstlp.height; ++i) mvwprintw(win, cstlp.y + i, cstlp.x, " ");
	for(int i = 0; i < cstlp.height; ++i) mvwprintw(win, cstlp.y + i, cstlp.x + cstlp.width - 1, " ");
	mvwprintw(win, cstlp.y, cstlp.x + (cstlp.width - 14) / 2, "Constellations");
	attroff(COLOR_PAIR(INFO_BAR));
	for(int i = 1; i < cstlp.height - 1; ++i) {
		for(int j = 1; j < cstlp.width - 1; ++j) mvwprintw(win, cstlp.y + i, cstlp.x + j, " ");
		if(cstlp.curse_pos - cstlp.row_pos == i - 1) {
			attron(COLOR_PAIR(INFO_BAR));
			mvwprintw(win, cstlp.y + i, cstlp.x + 1, "%-2d %.*s", cstlp.row_pos + i, cstlp.width - 2, CONSTELS[cstlp.row_pos + i - 1].name);
			attroff(COLOR_PAIR(INFO_BAR));
		}else mvwprintw(win, cstlp.y + i, cstlp.x + 1, "%-2d %.*s", cstlp.row_pos + i, cstlp.width - 2, CONSTELS[cstlp.row_pos + i - 1].name);
	}
}
// Constellation prompt window END

int main(int argc, char** argv) {
	int opt, s_flag = 0, t_flag = 0, d_flag = 0, l_flag = 0;
	opterr = 0;
	while((opt = getopt(argc, argv, "s:t:d:l:h")) != -1) {
		switch(opt) {
		case 's':
			stars_file = optarg;
			if(s_flag) {
				fputs("Duplicate option -s\n", stderr);
				exit(EXIT_FAILURE);
			}
			s_flag = 1;
			break;
		case 't':
			tracks_file = optarg;
			if(t_flag) {
				fputs("Duplicate option -t\n", stderr);
				exit(EXIT_FAILURE);
			}
			t_flag = 1;
			break;
		case 'd':
			debug_file = optarg;
			if(d_flag) {
				fputs("Duplicate option -d\n", stderr);
				exit(EXIT_FAILURE);
			}
			d_flag = 1;
			break;
		case 'l':
			star_compute_limit = atoi(optarg);
			if(star_compute_limit <= 0) {
				puts(HELP);
				exit(EXIT_FAILURE);
			}
			if(l_flag) {
				fputs("Duplicate option -l\n", stderr);
				exit(EXIT_FAILURE);
			}
			l_flag = 1;
			break;
		case 'h':
			puts(HELP);
			exit(0);
		default:
			puts(HELP);
			exit(EXIT_FAILURE);
		}
	}

	if(debug_file) {
		debug_fp = fopen(debug_file, "w");
		if(!debug_fp) {
			fprintf(stderr, "TSky startup error: cannot open %s\n", debug_file);
			exit(EXIT_FAILURE);
		}
	}

	srand(time(NULL));
	FILE* fp = fopen(stars_file, "r");
	if(!fp) {
		fprintf(stderr, "TSky startup error: cannot open %s\n", stars_file);
		if(debug_fp) fclose(debug_fp);
		exit(EXIT_FAILURE);
	}
	int star_count = 0;
	while(1) {
		int p = parse_simbad(fp, stars+star_count, debug_fp);
		if(p == -1) break;
		else if(p == -2) continue;
		star_compute(stars+star_count, R);
		++star_count;
	}
	fclose(fp);
	if(star_compute_limit > star_count) star_compute_limit = star_count;
	qsort(stars, star_count, sizeof(Star), &star_comp);
	int track_count = 0;
	if(tracks_file) {
		fp = fopen(tracks_file, "r");
		if(!fp) {
			fprintf(stderr, "TSky startup error: cannot open %s\n", tracks_file);
			if(debug_fp) fclose(debug_fp);
			for(int i = 0; i < star_count; ++i) star_free(stars+i);
			exit(EXIT_FAILURE);
		}
		while(1) {
			int p = parse_track(fp, tracks+track_count, stars, star_count, debug_fp);
			if(p == -1) break;
			else if(p == -2) continue;
			++track_count;
		}
		fclose(fp);
	}

	int exit_status = 0;
	win = initscr();
	Viewport vp;
	vp_init(&vp, LINES, COLS, VP_DEFAULT_X, VP_DEFAULT_Y, VP_DEFAULT_Z);
	if(LINES < WIN_Y_REQ || COLS < WIN_X_REQ) {
		endwin();
		fputs("TSky startup error: window too small\n", stderr);
		exit_status = EXIT_FAILURE;
		goto tsky_end;
	}
	curs_set(0);
	keypad(win, 1);
	cbreak();
	noecho();
	start_color();
	use_default_colors();
	mousemask(ALL_MOUSE_EVENTS, NULL);
	init_pair(STAR_LABEL, COLOR_BLACK, COLOR_WHITE);
	init_pair(GRID, COLOR_GREEN, -1);	
	init_pair(INFO_BAR, COLOR_WHITE, COLOR_CYAN);
	init_pair(TRACK, COLOR_MAGENTA, -1);
	init_pair(BOUND, COLOR_YELLOW, -1);
	init_pair(STAR_TYPE_M, COLOR_RED, -1);
	init_pair(STAR_TYPE_K, COLOR_RED, -1);
	init_pair(STAR_TYPE_G, COLOR_RED, -1);
	init_pair(STAR_TYPE_F, COLOR_BLUE, -1);
	init_pair(STAR_TYPE_A, COLOR_BLUE, -1);
	init_pair(STAR_TYPE_B, COLOR_CYAN, -1);
	init_pair(STAR_TYPE_O, COLOR_CYAN, -1);
	init_pair(DEBUG_MARK, COLOR_WHITE, COLOR_YELLOW);

	if(debug_fp) fprintf(debug_fp, "Window X=%d Window Y=%d\nLoaded %d stars, %d tracks\n", LINES, COLS, star_count, track_count);
	
	tsky_draw(win, &vp);
	int prompt_flag = 0, prompt_base_pos = 0, prompt_pos = 0;
	int ch;
	while(ch = getch()) {
		if(ch == KEY_RESIZE) {
			vp_resize(&vp, LINES, COLS);
			tsky_draw(win, &vp);
			prompt_flag = prompt_base_pos = prompt_pos = 0;
			goto loop_end;
		}else if(vp.info_bar == 0 && ch == 'i') {
			vp.info_bar = 1;
			vp_resize(&vp, LINES, COLS);
			tsky_draw(win, &vp);
			goto loop_end;
		}

		if(prompt_flag) {
			if(prompt_flag == 3) {
				if(ch == KEY_DOWN && cstlp.curse_pos < CONSTEL_COUNT - 1) {
					++cstlp.curse_pos;		
					if(cstlp.curse_pos >= cstlp.row_pos + cstlp.height - 2) {
						cstlp.row_pos = cstlp.curse_pos - cstlp.height + 3;
					}
					tsky_draw_cstlp(win);
				}else if(ch == KEY_UP && cstlp.curse_pos > 0) {
					--cstlp.curse_pos;	
					if(cstlp.curse_pos <= cstlp.row_pos) {
						cstlp.row_pos = cstlp.curse_pos;
					}
					tsky_draw_cstlp(win);
				}else if(ch == KEY_ENTER || ch == '\n') {
					Constel c = CONSTELS[cstlp.curse_pos];
					Vec3 sum = vnew(0, 0, 0);
					for(int i = 2; i < c.bound_size; i += 2) sum = vadd(sum, sph2car(vnew(R, M_PI / 2 - c.bounds[i + 1], c.bounds[i])));
					aim_at(&vp, sum);
					vp.auto_hl = 0;
					vp.active_constel = cstlp.curse_pos;
					prompt_flag = 0;
					tsky_draw(win, &vp);
				}else if(ch == 'x') {
					prompt_flag = 0;
					tsky_draw(win, &vp);
				}
				goto loop_end;
			}

			if(ch == KEY_BACKSPACE) {
				if(prompt_pos > prompt_base_pos) mvwprintw(win, vp.y_size, --prompt_pos, " ");
			}else if(ch == KEY_ENTER || ch == '\n') {
				char* user_input = (char*)calloc(prompt_pos - prompt_base_pos + 1, sizeof(char));
				for(int i = prompt_base_pos; i < prompt_pos; ++i) user_input[i - prompt_base_pos] = mvwinch(win, vp.y_size, i);
				int draw_screen_flag = 0, not_found_flag = 0, i = 0;
				if(prompt_flag == 1) {
					for(; i < star_compute_limit; ++i) if(any_case_match(star_preferred_name(stars+i), user_input)) break;
					if(i < star_compute_limit) {
						vp.star_focus = stars+i;
						aim_at(&vp, stars[i].car);
						draw_screen_flag = 1;
					}else not_found_flag = 1;
				}else if(prompt_flag == 2) {
					for(; i < track_count; ++i) if(any_case_match(tracks[i].name, user_input)) break;	
					if(i < track_count) {
						vp.auto_hl = 0;
						vp.active_track = i;
						aim_at(&vp, tracks[i].center);
						draw_screen_flag = 1;
					}else not_found_flag = 1;
				}
				free(user_input);

				attroff(COLOR_PAIR(INFO_BAR));
				if(draw_screen_flag) tsky_draw(win, &vp);
				if(not_found_flag) {
					tsky_draw_info_bar(win, &vp, 1);
					attron(COLOR_PAIR(INFO_BAR));
					mvwprintw(win, vp.y_size, vp.x_size - 9, "NOT FOUND");
					attroff(COLOR_PAIR(INFO_BAR));
				}
				prompt_flag = prompt_base_pos = prompt_pos = 0;
			}else {
				if(prompt_pos < vp.x_size) mvwprintw(win, vp.y_size, prompt_pos++, "%c", ch);
			}
			goto loop_end;
		}

		Vec3 ax = {NAN, NAN, NAN};
		double ang = 1;
		int view_change_flag = 0, rotate_flag = 0;
		
		if(ch == 'q') break;
		else if(ch == KEY_UP) {
			ax = vp.vx;
			ang = step_ang;
			view_change_flag = rotate_flag = 1;
		}else if(ch == KEY_DOWN) {
			ax = vp.vx;
			ang = -step_ang;
			view_change_flag = rotate_flag = 1;
		}else if(ch == KEY_LEFT) {
			ax = vp.vy;
			ang = -step_ang;
			view_change_flag = rotate_flag = 1;
		}else if(ch == KEY_RIGHT) {
			ax = vp.vy;
			ang = step_ang;
			view_change_flag = rotate_flag = 1;
		}else if(ch == '[') {
			ax = vp.vz;
			ang = -step_ang;
			view_change_flag = rotate_flag = 1;
		}else if(ch == ']') {
			ax = vp.vz;
			ang = step_ang;
			view_change_flag = rotate_flag = 1;
		}else if(ch == '=' && vp.zoom < ZOOM_MAX) {
			++vp.zoom;
			vp.vx = vmultc(vp.vx, pow(ZOOM_FACTOR, vp.zoom) * vnorm(VP_DEFAULT_X) / vnorm(vp.vx));
			vp.vy = vmultc(vp.vy, pow(ZOOM_FACTOR, vp.zoom) * vnorm(VP_DEFAULT_Y) / vnorm(vp.vy));
			step_ang = DEFAULT_STEP_ANG * pow(ZOOM_FACTOR, vp.zoom);
			view_change_flag = 1;
		}else if(ch == '-' && vp.zoom > ZOOM_MIN) {
			--vp.zoom;
			vp.vx = vmultc(vp.vx, pow(ZOOM_FACTOR, vp.zoom) * vnorm(VP_DEFAULT_X) / vnorm(vp.vx));
			vp.vy = vmultc(vp.vy, pow(ZOOM_FACTOR, vp.zoom) * vnorm(VP_DEFAULT_Y) / vnorm(vp.vy));
			step_ang = DEFAULT_STEP_ANG * pow(ZOOM_FACTOR, vp.zoom);
			view_change_flag = 1;
		}else if(ch == 'r') {
			vp.vx = VP_DEFAULT_X;
			vp.vy = VP_DEFAULT_Y;
			vp.vz = VP_DEFAULT_Z;
			view_change_flag = 1;
		}else if(ch == KEY_MOUSE) {
			MEVENT event;
			getmouse(&event);
			if(vp.star_focus) {
				vp.star_focus = NULL;
				tsky_draw(win, &vp);
			}
			Star* st = vp.pixels[event.x + event.y * vp.x_size];
			if(st && tsky_draw_label(win, &vp, event.y, event.x, star_preferred_name(st)) == 0) vp.star_focus = st;
		}else if(ch == 'c') {
			if(vp.x_size > 14) {
				tsky_draw_info_bar(win, &vp, 0);
				int prompt_width = vp.x_size > 28 ? 24 : vp.x_size - 4;
				cstlp.x = (vp.x_size - prompt_width) / 2;
				cstlp.y = 2;
				cstlp.width = prompt_width;
				cstlp.height = vp.y_size - 4;
				cstlp.row_pos = 0;
				cstlp.curse_pos = 0;
				tsky_draw_cstlp(win);
				prompt_flag = 3;
			}
		}else if(ch == 'x') {
			vp.active_track = vp.active_constel = -1;
			vp.auto_hl = 0;
			vp.star_focus = NULL;
			view_change_flag = 1;
		}else if(ch == 'a') {
			if(!vp.auto_hl) {
				vp.active_track = vp.active_constel = -1;
				vp.auto_hl = 1;
			}else vp.auto_hl = 0;
			view_change_flag = 1;
		}else if(ch == ' ') {
			vp.spin = 1;
			tsky_draw_info_bar(win, &vp, 1);
			nodelay(win, 1);
			while(true) {
				sleep(1);
				int ch = getch();
				if(ch == ' ') break;
				Quat r = rotq(vp.vy, step_ang);
				vp.vx = rotate(r, vp.vx);
				vp.vy = rotate(r, vp.vy);
				vp.vz = rotate(r, vp.vz);
				tsky_draw(win, &vp);
			}
			vp.spin = 0;
			nodelay(win, 0);
			view_change_flag = 1;
		}else if(ch == 'i') {
			vp.info_bar = 0;
			vp_resize(&vp, LINES, COLS);
			view_change_flag = 1;
		}
		
		if(vp.info_bar == 0 && (ch == 'f' || ch == 'h' || ch == 't')) goto loop_end;
		if(ch == 'f') {
			tsky_draw_info_bar(win, &vp, 0);
			attron(COLOR_PAIR(INFO_BAR));
			prompt_flag = 1;
			prompt_base_pos = prompt_pos = 12;
			mvwprintw(win, vp.y_size, 0, "Enter name: ");
		}else if(ch == 'h') {
			tsky_draw_info_bar(win, &vp, 0);
			attron(COLOR_PAIR(INFO_BAR));
			mvwprintw(win, vp.y_size, 0, HELP_IN); 
			attroff(COLOR_PAIR(INFO_BAR));
		}else if(ch == 't') {
			tsky_draw_info_bar(win, &vp, 0);
			attron(COLOR_PAIR(INFO_BAR));
			prompt_flag = 2;
			prompt_base_pos = prompt_pos = 12;
			mvwprintw(win, vp.y_size, 0, "Enter name: ");
		}

		if(view_change_flag && !prompt_flag) {
			if(rotate_flag) {
				Quat r = rotq(ax, ang);
				vp.vx = rotate(r, vp.vx);
				vp.vy = rotate(r, vp.vy);
				vp.vz = rotate(r, vp.vz);
			}
			tsky_draw(win, &vp);
		}

loop_end:
		if(debug_fp) fflush(debug_fp);
	}	

	endwin();
tsky_end:
	delwin(win);
	if(debug_fp) {
		fflush(debug_fp);
		fclose(debug_fp);
	}
	vp_free(&vp);
	for(int i = 0; i < star_count; ++i) star_free(stars+i); 
	for(int i = 0; i < track_count; ++i) track_free(tracks+i); 
	return exit_status;
}
