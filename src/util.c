#include <ctype.h>
#include <string.h>

#include "util.h"

int any_case_match(char* str1, char* str2) {
	int len = strlen(str1);
	if(len != strlen(str2)) return 0;
	for(int i = 0; i < len; ++i) if(tolower(str1[i]) != tolower(str2[i])) return 0;
	return 1;
}
