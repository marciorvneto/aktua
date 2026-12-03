#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"
#include "platform.h"
#include "interpreter.h"

static char *shift(int *argc, char ***argv){
	char *arg = **argv;
	(*argc)--;
	(*argv)++;
	return arg;
}

static bool parse_size(const char *s, size_t *out){
	char *end;
	unsigned long long n = strtoull(s, &end, 10);
	if(s == end) return false;
	if(n == 0) return false;

	size_t multiplier = 1;
	switch(*end){
		case '\0': break;
		case 'K': multiplier = 1024; break;
		case 'k': multiplier = 1024; break;

		case 'M': multiplier = 1024 * 1024; break;
		case 'm': multiplier = 1024 * 1024; break;

		case 'G': multiplier = 1024 * 1024 * 1024; break;
		case 'g': multiplier = 1024 * 1024 * 1024; break;

		default: return false;
	}
	if(*end != '\0' && end[1] != '\0') return false;
	
	*out = multiplier * n;
	return true;
}

int main(int argc, char **argv){
	platform_init();
	atexit(platform_exit);
	RunStats run_stats = {0};

	char *program = shift(&argc, &argv); // aktua

	char *exe_path_owned = platform_exe_path();
	char *exe_path       = exe_path_owned ? exe_path_owned : program;
	size_t arena_size    = 64 * 1024 * 1024;

	char *env_size = getenv("AKTUA_ARENA_SIZE");
	if(env_size != NULL && !parse_size(env_size, &arena_size)){
		fprintf(stderr, "AKTUA_ARENA_SIZE expects a size, e.g. 256M\n");
		return 1;
	}

	if(argc > 0 && strcmp(argv[0], "--arena-size") == 0){
		shift(&argc, &argv);
		if(argc == 0 || !parse_size(shift(&argc, &argv), &arena_size)){
			fprintf(stderr, "--arena-size expects a size, e.g. 256M\n");
			return 1;
		}
	}


	Arena ta             = arena_create(arena_size);
	Arena pa             = arena_create(arena_size);
	Arena fa             = arena_create(arena_size);

	if(ta.base == NULL || pa.base == NULL || fa.base == NULL) {
		// Error during one of the mallocs
		fprintf(stderr, "Could not allocate three %zu MB arenas\n", arena_size / (1024 * 1024));
		cleanup(&ta, &pa, &fa, exe_path_owned);
		return 1;
	}

	Environment e = env_create(&pa, &fa, &run_stats, exe_path);

	if(argc == 0){
		int code = launch_repl(&ta, &e, program, false);
		cleanup(&ta, &pa, &fa, exe_path_owned);
		return code;
	}

	char *cmd = shift(&argc, &argv);

	if(strcmp(cmd, "-h") == 0 || strcmp(cmd, "--help") == 0) {
			print_usage();
			cleanup(&ta, &pa, &fa, exe_path_owned);
			exit(0);
	}
	if(strcmp(cmd, "-v") == 0 || strcmp(cmd, "--version") == 0) {
			print_version();
			cleanup(&ta, &pa, &fa, exe_path_owned);
			exit(0);
	}
	if(strcmp(cmd, "-q") == 0 || strcmp(cmd, "--quiet") == 0) {
			int code = launch_repl(&ta, &e, program, true);
			cleanup(&ta, &pa, &fa, exe_path_owned);
			return code;
	}

	if(strcmp(cmd, "--builtins") == 0) {
			print_builtins();
			cleanup(&ta, &pa, &fa, exe_path_owned);
			exit(0);
	}
	if(strcmp(cmd, "--ast") == 0) {
			if(argc == 0){ print_usage(); cleanup(&ta, &pa, &fa, exe_path_owned); exit(1); }
			char *path = shift(&argc, &argv);
			FILE *f    = fopen(path, "r");
			int code   = 0;
			if(f != NULL){
				code = print_program_ast(&e, f);
			}else{
				fprintf(stderr, "Could not load file at %s\n", path);
				return 1;
			}
			cleanup(&ta, &pa, &fa, exe_path_owned);
			fclose(f);
			return code;
	}

	// Quick arguments check

	if(argc > 0){
		fprintf(stderr, "Unexpected argument '%s' (options go before the script)\n", argv[0]);
		cleanup(&ta, &pa, &fa, exe_path_owned);
		return 1;
	}


	// Launch a program

	FILE *f = fopen(cmd, "r");

	if(f != NULL){
		int code = run_program(&ta, &e, f, cmd);
		if(run_stats.failed_asserts > 0 || run_stats.runtime_errors > 0){ 
			fprintf(stderr, "%zu assertion(s) failed, %zu runtime error(s)\n",
					run_stats.failed_asserts, run_stats.runtime_errors);
			return 1; 
		}
		fclose(f);
		return code;
	}else{
		fprintf(stderr, "Could not load file at %s\n", cmd);
		return 1;
	}

	return 0;
}
