#include <sys/stat.h>
#include <stdio.h>
#include <time.h>
void FILE_TIME(char* fileName, int* len, long long* timestamp) {
	struct stat s;
	time_t modtime;
	struct tm* t_ptr;
	int year, mon, mday, hour, min, sec;
	char c;
	if (*len <= 0) {
		*timestamp = -1;
		return;
	}
	c = fileName[*len];
	fileName[*len] = '\0';
	if (stat(fileName, &s) < 0) {
		perror(fileName);
		fileName[*len] = c;
		*timestamp = -1;
		return;
	}
	fileName[*len] = c;
	modtime = s.st_mtime;
	t_ptr = localtime(&modtime);
	year = t_ptr->tm_year + 1900;
	mon = t_ptr->tm_mon + 1;
	mday = t_ptr->tm_mday;
	hour = t_ptr->tm_hour;
	min = t_ptr->tm_min;
	sec = t_ptr->tm_sec;
	*timestamp = year * 10000000000 + mon * 100000000 + mday * 1000000 + hour * 10000 + min * 100 + sec;
	if (*timestamp <= 190000000000) *timestamp = 0;
}

#ifndef _WIN32
/* gfortran (Linux) external name: lower case with a trailing underscore */
void file_time_(char* fileName, int* len, long long* timestamp) {
	FILE_TIME(fileName, len, timestamp);
}
#endif