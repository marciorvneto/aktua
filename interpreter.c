#include <assert.h>
#include <ctype.h>
#include <complex.h>
#include <errno.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <stdarg.h>
#include <math.h>
#include <float.h>
#include <sys/types.h>
#include <unistd.h>

#include "platform.h"
#include "lineedit.h"
#include "core.h"
#include "ir.h"
#include "plot.h"

#define AKTUA_VERSION "0.4.0"
#define DISPLAY_SIG 6

#define POLY_CANCEL_TOL (64 * DBL_EPSILON)
#define ENV_INITIAL_VARS 64

#define GCD_TOL 1e-9
#define ABERTH_TOL 1e-12
#define ABERTH_MAX_ITER 1000

#define ARGS_VARIADIC SIZE_MAX

// Integer exponent check shared by polynomial and transfer function powers
#define POW_MAX_EXP 1000


//============================== 
//
//    Arena
//
//============================== 

Arena arena_create(size_t capacity){
	Arena a;
	a.base     = malloc(capacity);
	a.offset   = 0;
	a.capacity = capacity;
	return a;
}

void arena_destroy(Arena *a){
	free(a->base);
}

void *arena_alloc(Arena *a, size_t size){
	size_t aligned_offset = ALIGN_ALLOC(a->offset, ALIGNMENT);
	if(aligned_offset + size > a->capacity){
		fprintf(stderr,
				"Out of memory: the %zu MB arena is full.\n"
				"Memory is released when a function returns, so a loop that keeps\n"
				"building new values grows until then. Preallocate with zeros() and\n"
				"assign elements, or move the loop body into a function.\n",
				a->capacity / (1024 * 1024));
		exit(1);
	}
	a->offset = aligned_offset + size;
	memset(a->base + aligned_offset, 0, size);
	return a->base + aligned_offset;
}

ArenaMark arena_save(Arena *a){
	return (ArenaMark) { a->offset };
}

void arena_restore(Arena *a, ArenaMark mark){
	a->offset = mark.pos;
}

#define CONCAT_INTERNAL(x,y) x##y
#define CONCAT(x, y) CONCAT_INTERNAL(x, y)
#define SCRATCH_SCOPE(arena)                                          \
        for(                                                          \
						ArenaMark CONCAT(scratch_, __LINE__) = arena_save(arena), \
						                 *_once = &CONCAT(scratch_, __LINE__);    \
						_once;                                                    \
						arena_restore(arena, CONCAT(scratch_, __LINE__)), _once = NULL)

//============================== 
//
//    Formatting
//
//============================== 


int format_number(char *buf, size_t n, double x, int sig){
  if(isnan(x)) return snprintf(buf, n, "nan");
  if(isinf(x)) return snprintf(buf, n, x > 0 ? "inf" : "-inf");
  if(x == 0)   x = 0;
  if(x == trunc(x) && fabs(x) < 1e15) return snprintf(buf, n, "%.0f", x);
  return snprintf(buf, n, "%.*g", sig, x);
}

//============================== 
//
//    Data structures
//
//============================== 


struct AST;

int function_repr(Arena *a, size_t argc_min, size_t argc_max, const char *id, char *buf){
	if(argc_max == ARGS_VARIADIC){
		int printed = sprintf(buf, "%s: fn(%zu+)", id, argc_min);
		buf[printed] = '\0';
		return printed;
	}else if(argc_min == argc_max){
		int printed = sprintf(buf, "%s: fn(%zu)", id, argc_min);
		buf[printed] = '\0';
		return printed;
	}else{
		int printed = sprintf(buf, "%s: fn(%zu-%zu)", id, argc_min, argc_max);
		buf[printed] = '\0';
		return printed;
	}
}


// --------------- Tensors ----------------------

int tensor_init(Arena *a, Tensor *t, size_t ndim, size_t *sizes, DType dtype){
  if(ndim == 0 || ndim > MAX_DIMS) return 1;

  size_t nele = 1;
  for(size_t i = 0; i < ndim; i++) nele *= sizes[i];

  t->ndim  = ndim;
  t->dtype = dtype;
  t->count = nele;

  if(dtype == DTYPE_REAL) {
    if((t->data.re = arena_alloc(a, nele * sizeof(double))) == NULL) return 1;
  }else{
    if((t->data.cx = arena_alloc(a, nele * sizeof(double complex))) == NULL) return 1;
  }


  for(size_t i = 0; i < ndim; i++) t->sizes[i] = sizes[i];

  // Example
  // sizes   = [2,  3,  4, 5]
  // strides = [60, 20, 5, 1]
  //

  t->strides[ndim - 1] = 1;
  for(size_t d = ndim - 1; d-- > 0;){
    t->strides[d] = t->sizes[d + 1] * t->strides[d + 1];
  }

  return 0;
}

// Allocates out with the same sizes AND strides of src, but a fresh
// data buffer.
int tensor_init_like(Arena *a, Tensor *out, Tensor *src, DType dtype){
	size_t elsize = dtype == DTYPE_REAL ? sizeof(double) : sizeof(double complex);
	void *buf     = arena_alloc(a, src->count * elsize);
	if(buf == NULL) return 1;
	*out          = *src;
	out->dtype    = dtype;
	if(dtype ==  DTYPE_REAL) out->data.re = buf;
	else                     out->data.cx = buf;
	return 0;
}

double complex tensor_get_cx(Tensor *t, size_t offset){
  return t->dtype == DTYPE_COMPLEX ? t->data.cx[offset] : t->data.re[offset];
}

void tensor_unravel_index(Tensor *t, size_t *indices, size_t index){
  // Unravels the indices following a row-major convention
  // Idea: Given a tensor's sizes, such as
  //       sizes   = [a,b,c,d]
  //       a set of row-major indices
  //       indices = [i,j,k,l]
  //       maps to the index:
  //       index   = bcd*i + cd*j + d*k + l
  //
  //       By repeatedly taking the % between the index and
  //       the sizes, we can recover the coefficients
  
  for(size_t d = t->ndim; d-- > 0;){
    indices[d] =  index % t->sizes[d];
    index     /= t->sizes[d];
  }
}

size_t tensor_get_offset(Tensor *t, size_t *indices){
  size_t offset = 0;
  for(size_t d = t->ndim; d-- > 0;) offset += t->strides[d] * indices[d];
  return offset;
}

void tensor_swap_axes(Tensor *t, size_t a, size_t b){
  size_t tmp    = t->sizes[a];
  t->sizes[a]   = t->sizes[b];
  t->sizes[b]   = tmp;
  tmp           = t->strides[a];
  t->strides[a] = t->strides[b];
  t->strides[b] = tmp;
}

int tensor_dot(Arena *arena, Tensor *a, Tensor *b, double complex *out){
  if(a->ndim != 1 || b->ndim != 1) return 1;
  if(a->sizes[0] != b->sizes[0])   return 1;
  *out = 0;
  for(size_t k = 0; k < a->count; k++){
    *out += tensor_get_cx(a, k * a->strides[0]) *
            tensor_get_cx(b, k * b->strides[0]);
  }
  return 0;
}

int tensor_contract(Arena *arena, Tensor *a, Tensor *b, Tensor *out){
  // Assume the following sizes:
  // a: [a1,a2,a3,a4]
  // b: [b1,b2,b3]
  // a @ b -> [a1,a2,a3,a4] @ [b1,b2,b3] -> [a1,a2,a3 | b2, b3]
  // Notice that a4 must be equal to b1.

  if(a->sizes[a->ndim - 1] != b->sizes[0]) return 1;
  size_t ndim_out          =  a->ndim + b->ndim - 2;
  DType dtype              =  DTYPE_COMPLEX;

  if(ndim_out > MAX_DIMS) return 1;

  if(a->dtype == DTYPE_REAL && b->dtype == DTYPE_REAL) dtype = DTYPE_REAL;

  size_t out_sizes[MAX_DIMS] = {0};
  //  0,  1,  2,  3,  4,  5,  6
  //  --------------------------
  // [a0, a1, a2, a3]             -> ndims = 4
  // [b0, b1, b2]                 -> ndims = 3
  // [a0, a1, a2, b1, b2]         -> ndims = 5
  //          ^
  for(size_t i = 0; i < a->ndim - 1; i++) out_sizes[i]               = a->sizes[i];
  for(size_t i = 1; i < b->ndim    ; i++) out_sizes[i + a->ndim - 2] = b->sizes[i];
  
  if(tensor_init(arena, out, ndim_out, out_sizes, dtype) != 0) return 1;

  // If C      = A @ B
  //    Cijklm = sum (Aijkd * Bdlm)
  //                 d in [0, last dim)
  size_t last_ndim            = b->sizes[0];
  size_t out_indices[MAX_DIMS] = {0};
  for(size_t linear = 0; linear < out->count; linear++){
    double sum          = 0;
    double complex csum = 0;

    size_t a_base = 0;
    size_t b_base = 0;
    tensor_unravel_index(out, out_indices, linear); // row-first indices, consistent with out
    for(size_t d = 0; d < a->ndim - 1; d++) a_base += a->strides[d] * out_indices[d];
    for(size_t d = 1; d < b->ndim    ; d++) b_base += b->strides[d] * out_indices[d + a->ndim - 2];

    if(out->dtype == DTYPE_REAL){
      for(size_t k = 0; k < last_ndim; k++){
        sum  += a->data.re[a_base + k * a->strides[a->ndim - 1]] *
                b->data.re[b_base + k * b->strides[0]];
      }
    }else{
      for(size_t k = 0; k < last_ndim; k++){
        csum += tensor_get_cx(a, a_base + k * a->strides[a->ndim - 1]) *
                tensor_get_cx(b, b_base + k * b->strides[0]);
      }
    }

    if(out->dtype == DTYPE_REAL)    out->data.re[linear] = sum;
    if(out->dtype == DTYPE_COMPLEX) out->data.cx[linear] = csum;
  }


  return 0;
}





// --------------- Polynomials ----------------------

// Example: 3x2 - 5x + 1:
// coeffs     = [1, -5, 3]
// num_coeffs = 3
// deg        = 2

Polynomial alloc_poly(Arena *a, size_t deg){
	Polynomial p;
	p.num_coeffs = deg + 1;
	p.deg        = deg;
	p.coeffs     = arena_alloc(a, p.num_coeffs * sizeof(double));
	memset(p.coeffs, 0, p.num_coeffs * sizeof(double));
	return p;
}

int poly_repr(Arena *a, Polynomial *p, char *buf, char *variable){
	int printed = 0;
  if(variable == NULL){
    variable = "x";
  }
	// Highest power first: 3 x^2 - 5 x + 1
	for(size_t i = p->num_coeffs; i-- > 0;){
		double coef = p->coeffs[i];
		if(coef == 0) continue;

		// The sign goes in the separator, so we get "- 5 x" instead of "+ -5 x"
		if(printed == 0){
			if(coef < 0) printed += sprintf(buf + printed, "-");
		}else{
			printed += sprintf(buf + printed, coef < 0 ? " - " : " + ");
		}

		double mag = fabs(coef);
		char cbuf[32];
		format_number(cbuf, sizeof(cbuf), mag, DISPLAY_SIG);

		// A coefficient of 1 is implicit, except on the constant term
		if(i == 0 || mag != 1) printed += sprintf(buf + printed, "%s", cbuf);
		if(i > 0 && mag != 1)  printed += sprintf(buf + printed, " ");
		if(i > 1)              printed += sprintf(buf + printed, "%s^%zu", variable, i);
		else if(i == 1)        printed += sprintf(buf + printed, "%s", variable);
	}
	if(printed == 0) printed += sprintf(buf, "0");
	buf[printed] = '\0';
  return printed;
}

// Appends to buf without ever writing past size; *len stops at size - 1
void buf_append(char *buf, size_t size, size_t *len, const char *fmt, ...){
  if(*len >= size) return;
  va_list args;
  va_start(args, fmt);
  int n = vsnprintf(buf + *len, size - *len, fmt, args);
  va_end(args);
  if(n < 0) return;
  *len = MIN(*len + (size_t)n, size - 1);
}

int transfer_function_repr(Arena *a, TransferFunction *tf, char *buf, size_t size){
  // The TF knows its own domain, so it picks the variable: s for CT, z for DT
  char *variable = tf->Ts > 0 ? "z" : "s";

  char num_buf[1024];
  char den_buf[1024];
  int num_size = poly_repr(a, &tf->num, num_buf, variable);
  int den_size = poly_repr(a, &tf->den, den_buf, variable);

  size_t printed = 0;
  buf[0] = '\0';

  bool den_is_one = tf->den.deg == 0 && tf->den.coeffs[0] == 1;
  if(den_is_one){
    // Nothing to divide by: print the numerator on one line
    buf_append(buf, size, &printed, "%s", num_buf);
  }else{
    int max_size    = MAX(num_size, den_size);
    int padding_num = (max_size - num_size) / 2;
    int padding_den = (max_size - den_size) / 2;

    // %*s pads with that many spaces
    buf_append(buf, size, &printed, "%*s%s\n", padding_num, "", num_buf);
    for(int i = 0; i < max_size; i++) buf_append(buf, size, &printed, "-");
    buf_append(buf, size, &printed, "\n%*s%s", padding_den, "", den_buf);
  }

  if(tf->Ts > 0) buf_append(buf, size, &printed, "\nTs = %g", tf->Ts);

  return printed;
}


char *alloc_string(Arena *a, size_t len){
	char *new_string = arena_alloc(a, len + 1);
	memset(new_string, 0, len + 1);
	return new_string;
}


//============================== 
//
//    Tokenization
//
//============================== 

// X-Macros for defining token types.
// I wanted more granular control over how those
// tokens were printed, so instead of defining
// a single X macro, I added a V macro for tokens
// that carry value information

#define TOK_TYPE_LIST              \
	V(TOK_KEYWORD,    "keyword")     \
	V(TOK_ID,         "id")          \
	V(TOK_NL,         "new line")    \
	X(TOK_EOF,        "end of file") \
	V(TOK_STRING,     "string")      \
	V(TOK_NUMBER,     "number")      \
	X(TOK_TRUE,       "'true'")      \
	X(TOK_FALSE,      "'false'")     \
	X(TOK_NOT,        "'not'")       \
	X(TOK_AND,        "'and'")       \
	X(TOK_OR,         "'or'")        \
	X(TOK_LPAREN,     "'('")         \
	X(TOK_RPAREN,     "')'")         \
	X(TOK_LBRACKET,   "'['")         \
	X(TOK_RBRACKET,   "']'")         \
	X(TOK_LCURLY,     "'{'")         \
	X(TOK_RCURLY,     "'}'")         \
	X(TOK_COMMA,      "','")         \
	X(TOK_DOT,        "'.'")         \
	X(TOK_COLON,        "':'")       \
	X(TOK_EQ,         "'='")         \
	X(TOK_DBL_EQ,     "'=='")        \
	X(TOK_NEQ,     "'!='")           \
	X(TOK_LT,         "'<'")         \
	X(TOK_GT,         "'>'")         \
	X(TOK_LEQ,        "'<='")        \
	X(TOK_GEQ,        "'>='")        \
	X(TOK_PLUS,       "'+'")         \
	X(TOK_MINUS,      "'-'")         \
	X(TOK_MUL,        "'*'")         \
	X(TOK_MOD,        "'%'")         \
	X(TOK_DIV,        "'/'")         \
	X(TOK_PLUS_EQ,    "'+='")        \
	X(TOK_MINUS_EQ,   "'-='")        \
	X(TOK_MUL_EQ,     "'*='")        \
	X(TOK_DIV_EQ,     "'/='")        \
	X(TOK_MOD_EQ,     "'%='")        \
	X(TOK_CARET_EQ,   "'^='")        \
	X(TOK_CARET,      "'^'")         \
	X(TOK_AT,         "'@'")         \
	X(TOK_SEMI,       "';'")         \
	X(TOK_TYPE_COUNT, " ")

typedef enum {
#define X(name, user) name,
#define V(name, user) name,
	TOK_TYPE_LIST
#undef X
#undef V
} TokenType;

typedef struct {
	TokenType type;
	char      *value;
	size_t     offset;
	size_t     line;
} Token;

const char *TOKEN_NAMES[] = {
#define X(id, name) [id] = name,
#define V(id, name) [id] = name,
	TOK_TYPE_LIST
#undef X
#undef V
};

void token_repr(Token *tok, char *buf, size_t size){
	switch(tok->type){
#define X(name, user) case name: { snprintf(buf, size, #name); break;}
#define V(name, user) case name: { snprintf(buf, size, "%-15s [%s]", #name, tok->value); break;}
		TOK_TYPE_LIST
#undef X
#undef V
	}
}

void token_print(Token *tok){
	char buf[256];
	token_repr(tok, buf, sizeof(buf));
	printf("%s\n", buf);
}

typedef struct {
	const char   *source;
	size_t       size;
	size_t       offset;
	size_t       line;
} Tokenizer;

int tokenizer_eat_char(Tokenizer *tokenizer, char c){
  const char *pos = tokenizer->source + tokenizer->offset;
  if(pos[0] == c){
    tokenizer->offset++;
    return 0;
  }
  return 1;
}


size_t tokenizer_is_id(const char *pos){
	if (!isalpha((unsigned char)pos[0]) && pos[0] != '_')
		return 0;
	size_t i = 1;
	while(isalnum((unsigned char)pos[i]) || pos[i] == '_'){
		i += 1;
	}
	return i;
}

size_t tokenizer_is_number(const char *pos){
	if(!isdigit(pos[0])) return 0;
	size_t i = 1;
	while(isdigit(pos[i])){
		i += 1;
	}
	if(pos[i] == '.' && isdigit(pos[i + 1])){
		// scientific notation
		i += 1;
	}
	while(isdigit(pos[i])){
		i += 1;
	}
  if((pos[i] == 'e' || pos[i] == 'E') &&
     (isdigit(pos[i + 1]) ||
      ((pos[i + 1] == '+' || pos[i + 1] == '-') && isdigit(pos[i + 2])))){
          i += (pos[i + 1] == '+' || pos[i + 1] == '-') ? 2 : 1;
          while(isdigit(pos[i])) i += 1;
  }       
	return i;
}


int tokenizer_lookahead(const char *pos, const char *symbol){
	if(strncmp(pos + 1, symbol, 1) == 0) return 1;
	return 0;
}
int tokenizer_is_symbol(const char *pos, const char *symbol){
	if(strncmp(pos, symbol, 1) == 0) return strlen(symbol);
	return 0;
}

int tokenizer_is_str(const char *pos, const char *str, size_t n){
	if(strncmp(pos, str, n) == 0) return 1;
	return 0;
}

Token tokenizer_make_symbol(Arena *a, TokenType type, Tokenizer *tokenizer, size_t symbol_len){
	Token tok = {
		.type  = type,
		.value = NULL,
	};
	size_t num_chars = symbol_len;
	tokenizer->offset += num_chars;
	return tok;
}

int tokenizer_eat_string(Arena *a, Tokenizer *tokenizer, Token *out){
	tokenizer_eat_char(tokenizer, '"');
	size_t first = tokenizer->offset;

	while(tokenizer->offset < tokenizer->size &&
			tokenizer->source[tokenizer->offset] != '"'  &&
			tokenizer->source[tokenizer->offset] != '\n'){
    if(tokenizer->source[tokenizer->offset] == '\\') tokenizer->offset++;
		tokenizer->offset++;
	}

	if(tokenizer->offset >= tokenizer->size || tokenizer->source[tokenizer->offset] != '"'){
		fprintf(stderr, "Unterminated string at offset %zu\n", first - 1);
		return 1;
	}

	size_t num_chars = tokenizer->offset - first;
	tokenizer_eat_char(tokenizer, '"');

	out->type  = TOK_STRING;
	out->value = arena_alloc(a, num_chars + 1);

  size_t j = 0; // <- Where the next character will be inserted

  for(size_t i = first; i < first + num_chars; i++){
    char c = tokenizer->source[i];
    if(c != '\\') {
      out->value[j++] = c;
      continue;
    }
    i++;
    switch(tokenizer->source[i]){
      case '"':  out->value[j++] = '"';  break;
      case '\\': out->value[j++] = '\\'; break;
      case 'n':  out->value[j++] = '\n'; break;
      case 't':  out->value[j++] = '\t'; break;
      default:
         fprintf(stderr, "Unknown escape '\\%c' in string at offset %zu\n", tokenizer->source[i], i - 1);
         return 1;
    }
  }
	out->value[j] = '\0';
	return 0;
}

// Keywords that tokenize to their own operator token instead of TOK_KEYWORD.
#define BOOLEAN_OP_KEYWORDS_LIST(W) \
        W(and, TOK_AND)             \
        W(or,  TOK_OR)              \
        W(not, TOK_NOT)

#define KEYWORD_FROM_OP(word, tok) X(word)

#define KEYWORDS_LIST                             \
        X(let)                                    \
        X(fn)                                     \
        X(if)                                     \
        X(else)                                   \
        X(elif)                                   \
        X(return)                                 \
        X(for)                                    \
        X(while)                                  \
        X(in)                                     \
        X(break)                                  \
        X(continue)                               \
        BOOLEAN_OP_KEYWORDS_LIST(KEYWORD_FROM_OP) \
        V(KEYWORDS_COUNT)

typedef enum {
#define X(x) kw_##x,
#define V(x) x,
  KEYWORDS_LIST
#undef X
#undef V
} Keyword;

const char *KEYWORDS[KEYWORDS_COUNT] = {
#define X(x) #x,
#define V(x)
  KEYWORDS_LIST
#undef X
#undef V
};

typedef struct {
	const char *word;
	TokenType   type;
} WordToken;

#define OP_TOKEN_ENTRY(word, tok) { #word, tok },
static const WordToken BOOLEAN_OP_TOKENS[] = {
	BOOLEAN_OP_KEYWORDS_LIST(OP_TOKEN_ENTRY)
};
#undef OP_TOKEN_ENTRY

// If the keyword at pos (of length len) is a boolean operator,
// writes its token type to *type and returns true.
static bool boolean_op_match(const char *pos, size_t len, TokenType *type){
	for(size_t i = 0; i < sizeof(BOOLEAN_OP_TOKENS)/sizeof(BOOLEAN_OP_TOKENS[0]); i++){
		if(strlen(BOOLEAN_OP_TOKENS[i].word) == len && strncmp(pos, BOOLEAN_OP_TOKENS[i].word, len) == 0){
			*type = BOOLEAN_OP_TOKENS[i].type;
			return true;
		}
	}
	return false;
}

static bool is_word_end(char c){
	return !isalnum((unsigned char)c) && c != '_';
}

size_t boolean_match(const char *pos){
	if(tokenizer_is_str(pos, "true",  4) && is_word_end(pos[4])) return 4;
	if(tokenizer_is_str(pos, "false", 5) && is_word_end(pos[5])) return 5;
	return 0;
}

size_t keywork_match(const char *pos){
  for(size_t i = 0; i < KEYWORDS_COUNT; i++){
    size_t len = strlen(KEYWORDS[i]);
    if(
        tokenizer_is_str(pos, KEYWORDS[i], len)
        && !isalnum((unsigned char)pos[len])
        && pos[len] != '_'
      )
    {
      return len;
    }
  }
  return 0;
}

Token tokenize_boolean(bool b){
	if(b) return (Token) { .type = TOK_TRUE };
	return       (Token) { .type = TOK_FALSE };
}

Token tokenize_keyword(Arena *a, const char *pos, size_t len){
  char *value = arena_alloc(a, len + 1);
  strncpy(value, pos, len);
  value[len] = '\0';
  Token tok = {
    .type  = TOK_KEYWORD,
    .value = value,
  };
  return tok;
}

void push_token(Token *tokens, size_t *num_tokens, size_t start, size_t line, Token tok){
	tok.line                = line;
	tok.offset              = start;
	tokens[(*num_tokens)++] = tok;
}

int tokenize(Arena *a, const char *line, size_t n, Token *tokens , size_t *num_tokens){
	Tokenizer tokenizer;
	tokenizer.source = line;
	tokenizer.offset = 0;
	tokenizer.line   = 1;
	tokenizer.size   = n;

	*num_tokens      = 0;
	int depth        = 0;

	while(tokenizer.offset < tokenizer.size){
		const char *pos = tokenizer.source + tokenizer.offset;
		size_t start    = tokenizer.offset;

		if(pos[0] == '\n'){
			if(depth == 0){
				Token tok = {
					.type = TOK_NL,
					.value = "\\n",
				};
				push_token(tokens, num_tokens, start, tokenizer.line, tok);
			}
			tokenizer.line++;
			tokenizer.offset++;
			continue;
		}

		if(pos[0] == '/' && pos[1] == '/'){
			while(tokenizer.offset < tokenizer.size && tokenizer.source[tokenizer.offset] != '\n') {
				tokenizer.offset++;
			}
			continue;
		}

		if(isspace(pos[0])){
			tokenizer.offset++;
			continue;
		}

		// Check for strings

		if(pos[0] == '"'){
			Token tok;
			if(tokenizer_eat_string(a, &tokenizer, &tok) != 0) return 1;
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		}

		// Check for booleans
		size_t boolean_len = boolean_match(pos);
		if(boolean_len > 0){
			Token tok = tokenize_boolean(boolean_len == 4); // True
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			tokenizer.offset += boolean_len;
			continue;
		}

		// Check for keywords
		size_t keyword_len = keywork_match(pos);
		if(keyword_len > 0){
			TokenType op_type;
			if(boolean_op_match(pos, keyword_len, &op_type)){
				Token tok = { .type = op_type };
				push_token(tokens, num_tokens, start, tokenizer.line, tok);
				tokenizer.offset += keyword_len;
				continue;
			}

			Token tok = tokenize_keyword(a, pos, keyword_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			tokenizer.offset += keyword_len;
			continue;
		}

		// Check for identifiers
		int id_size = tokenizer_is_id(pos);
		if(id_size > 0){
			char *value = arena_alloc(a, id_size + 1);
			strncpy(value, pos, id_size);
			value[id_size] = '\0';
			Token tok = {
				.type  = TOK_ID,
				.value = value,
			};
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			tokenizer.offset += id_size;
			// token_print(&tok);
			continue;
		}

		// Check for identifiers
		int num_size = tokenizer_is_number(pos);
		if(num_size > 0){
			char *value = arena_alloc(a, num_size + 1);
			strncpy(value, pos, num_size);
			value[num_size] = '\0';
			Token tok = {
				.type  = TOK_NUMBER,
				.value = value,
			};
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			tokenizer.offset += num_size;
			// token_print(&tok);
			continue;
		}
		// Check for binary operators
		size_t symbol_len = 0;
		if(tokenizer_is_symbol(pos, "+") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_PLUS_EQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, "-") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_MINUS_EQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, "*") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_MUL_EQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, "/") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_DIV_EQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, "%") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_MOD_EQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, "^") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_CARET_EQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, "=") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_DBL_EQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, "!") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_NEQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "+"))) {
			Token tok = tokenizer_make_symbol(a, TOK_PLUS, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "-"))) {
			Token tok = tokenizer_make_symbol(a, TOK_MINUS, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "*"))) {
			Token tok = tokenizer_make_symbol(a, TOK_MUL, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "%"))) {
			Token tok = tokenizer_make_symbol(a, TOK_MOD, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "/"))) {
			Token tok = tokenizer_make_symbol(a, TOK_DIV, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "^"))) {
			Token tok = tokenizer_make_symbol(a, TOK_CARET, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "@"))) {
			Token tok = tokenizer_make_symbol(a, TOK_AT, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};

		// Check for special symbols
		if(tokenizer_is_symbol(pos, "<") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_LEQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if(tokenizer_is_symbol(pos, ">") && tokenizer_lookahead(pos, "=")) {
			Token tok = tokenizer_make_symbol(a, TOK_GEQ, &tokenizer, 2);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "<"))) {
			Token tok = tokenizer_make_symbol(a, TOK_LT, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, ">"))) {
			Token tok = tokenizer_make_symbol(a, TOK_GT, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "="))) {
			Token tok = tokenizer_make_symbol(a, TOK_EQ, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "("))) {
			Token tok = tokenizer_make_symbol(a, TOK_LPAREN, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			depth++;
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, ")"))) {
			Token tok = tokenizer_make_symbol(a, TOK_RPAREN, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			depth--;
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "["))) {
			Token tok = tokenizer_make_symbol(a, TOK_LBRACKET, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			depth++;
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "]"))) {
			Token tok = tokenizer_make_symbol(a, TOK_RBRACKET, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			depth--;
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "{"))) {
			Token tok = tokenizer_make_symbol(a, TOK_LCURLY, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "}"))) {
			Token tok = tokenizer_make_symbol(a, TOK_RCURLY, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, ","))) {
			Token tok = tokenizer_make_symbol(a, TOK_COMMA, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, "."))) {
			Token tok = tokenizer_make_symbol(a, TOK_DOT, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, ":"))) {
			Token tok = tokenizer_make_symbol(a, TOK_COLON, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};
		if((symbol_len = tokenizer_is_symbol(pos, ";"))) {
			Token tok = tokenizer_make_symbol(a, TOK_SEMI, &tokenizer, symbol_len);
			push_token(tokens, num_tokens, start, tokenizer.line, tok);
			continue;
		};

		fprintf(stderr,"Unexpected character at offset %zu: %c\n", tokenizer.offset, pos[0]);
		return 1;

	}

	Token eof = { .type = TOK_EOF };
	push_token(tokens, num_tokens, tokenizer.offset, tokenizer.line, eof);
	return 0;

}

//============================== 
//
//    Parsing
//
//============================== 

// X-Macros are convenient here :)

#define AST_NODES_LIST        \
	      X(AST_PROGRAM)        \
	      X(AST_STATEMENT_LIST) \
	      X(AST_STATEMENT)      \
	      X(AST_LITERAL)        \
	      X(AST_ID)             \
	      X(AST_INDEXING)       \
	      X(AST_ARRAY)          \
	      X(AST_ROW)            \
	      X(AST_TUPLE)          \
	      X(AST_UNARY_OP)       \
	      X(AST_BINARY_OP)      \
	      X(AST_POSTFIX_OP)     \
	      X(AST_FN_CALL)        \
	      X(AST_PARAM)          \
	      X(AST_CALL)           \
	      X(AST_SLICE)          \
	      X(AST_KWARG)          \
	      X(AST_NODE_TYPE_COUNT)
				
typedef enum {
#define X(name) name,
	AST_NODES_LIST
#undef X
} ASTNodeType;


#define OP_TYPE_LIST \
	      X(OP_PLUS)   \
	      X(OP_MINUS)  \
	      X(OP_MUL)    \
	      X(OP_MOD)    \
	      X(OP_DIV)    \
	      X(OP_POW)    \
	      X(OP_TMUL)   \
				X(OP_DBL_EQ) \
				X(OP_GEQ)    \
				X(OP_LEQ)    \
				X(OP_LT)     \
				X(OP_GT)     \
				X(OP_AND)    \
				X(OP_OR)     \
				X(OP_NOT)    \
	      X(OP_TYPE_LIST_COUNT)

typedef enum {
#define X(name) name,
	OP_TYPE_LIST
#undef X
} OpType;

void op_type_repr(OpType type, char *buf){
	int repr_size = 0;
	switch(type){
#define X(name) case name: { repr_size = sprintf(buf, #name); break;}
#define V(name) case name: { repr_size = sprintf(buf, #name); break;}
		OP_TYPE_LIST
#undef X
#undef V
	}
	buf[repr_size] = '\0';
}

OpType op_from_tok(TokenType type){
	switch (type) {
		case TOK_PLUS:   return OP_PLUS;
	  case TOK_MINUS:  return OP_MINUS;
	  case TOK_MUL:    return OP_MUL;
	  case TOK_MOD:    return OP_MOD;
	  case TOK_DIV:    return OP_DIV;
	  case TOK_CARET:  return OP_POW;
	  case TOK_AT:     return OP_TMUL;
	  case TOK_DBL_EQ: return OP_DBL_EQ;
	  case TOK_GEQ:    return OP_GEQ;
	  case TOK_LEQ:    return OP_LEQ;
	  case TOK_LT:     return OP_LT;
	  case TOK_GT:     return OP_GT;
	  case TOK_AND:    return OP_AND;
	  case TOK_OR:     return OP_OR;
	  case TOK_NOT:    return OP_NOT;
		default:         UNREACHABLE("op_from_tok");
	}
}

typedef enum {
	STATEMENT_DECL_ASSIGN,
	STATEMENT_ASSIGN,
	STATEMENT_FUNCTION_DEF,
	STATEMENT_IF,
	STATEMENT_FOR,
	STATEMENT_WHILE,
	STATEMENT_RETURN,
	STATEMENT_BREAK,
	STATEMENT_CONTINUE,
	STATEMENT_EXPR,
} StatementType;

// Forward declarations
typedef struct AST AST;

struct AST {
	ASTNodeType   type;
  StatementType statement_type;
	AST*          parent;
	AST*          next; // Optional, useful for linked lists

	union {
		struct {
			size_t num_statements;
			AST    *statement_list;
		} program;

		struct {
			char          *dst;
			AST           *expr;
			AST           *tensor_indices;
			AST           *targets;
		} statement;

		struct {
			size_t count;
			AST    *first;
		} statement_list;

		struct {
			AST    *id;
			AST    *expr;
			AST    *block;
		} for_stmt;

		struct {
			AST    *expr;
			AST    *block;
		} while_stmt;

		struct {
			AST *condition;
			AST *if_block;
			AST *else_block;
      int else_is_elif;
		} if_stmt;

		struct {
			char   *id;
			AST    *params;
			AST    *block;
      size_t num_args;
		} fn_def;

    struct {
      char *id;
      AST  *default_value;
    } param;

		Value literal;

		struct   {
			size_t size;
			AST    *first;
		} array;

		struct   {
			size_t size;
			AST    *first;
		} row;

		struct   {
			size_t size;
			AST    *first;
		} tuple;

		struct   {
			char   *fn_name;
			size_t  num_arguments;
			size_t  num_kwargs;
			AST    *first_arg;
		} fn_call;

		struct   {
			AST *target;
			AST *first;
		} indexing;

		struct {
			OpType op;
			AST    *left;
			AST    *right;
		} binop;

		struct {
			OpType op;
			AST    *arg;
		} unop;

		struct {
			AST  *target;
			char *op;
		} postfix_op;

		struct {
			AST    *callee;
			size_t  num_arguments;
			size_t  num_kwargs;
			AST    *first_arg;
		} call;

		struct {
			char   *name;
			AST    *value;
		} call_arg;

		struct   {
			AST *start;
			AST *stop;
		} slice;


	} as;
};

void ast_node_repr(AST *ast, char *buf){
	int repr_size = 0;
	switch(ast->type){
#define X(name) case name:   { repr_size = sprintf(buf, #name); break;}
		AST_NODES_LIST
#undef X
	}
	buf[repr_size] = '\0';
}

void ast_node_print(AST *ast){
	char buf[256];
	ast_node_repr(ast, buf);
	printf("%s\n", buf);
}

typedef struct {
	Token      *tokens;
	size_t      num_tokens;
	size_t      next;
	// For debugging
	size_t      furthest;
	uint64_t    expected; // This might need to change if we have more than 64 token types
	const char *message;
	size_t      message_at;
} Parser;
static_assert(TOK_TYPE_COUNT <= 64, "Too many token types");

Token *parser_peek(Parser *parser){
	if(parser->next < parser->num_tokens) return &parser->tokens[parser->next];
	return &parser->tokens[parser->num_tokens - 1];
}

int parser_done(Parser *parser){
	return parser_peek(parser)->type == TOK_EOF;
}


AST *ast_alloc(Arena *pa, ASTNodeType type){
	AST *node = arena_alloc(pa, sizeof(AST));
	memset(node, 0, sizeof(AST));
	node->type = type;
	return node;
}

void parser_fail(Parser *parser, TokenType expected){
	if(parser->next > parser->furthest){
		// Further along always wins and starts a new bitset
		parser->furthest = parser->next;
		parser->expected = 0;
	}
	if(parser->next == parser->furthest){
		parser->expected |= (uint64_t)1 << expected;
	}
}

void parser_error(Parser *parser, size_t at, const char *message){
	if(parser->message == NULL){
		parser->message    = message;
		parser->message_at = at;
	}
}

Token *parser_eat(TokenType type, Parser *parser){
	if(parser_done(parser)) { parser_fail(parser, type); return NULL; }
	Token *next = parser_peek(parser);
	if(next->type == type){
		parser->next++;
		return next;
	}
	parser_fail(parser, type);
	return NULL;
}


Token *parser_keyword_eat(const char *expected, Parser *parser){
  Token *kw = parser_eat(TOK_KEYWORD, parser);
  if(kw == NULL) return NULL;
  if(strcmp(kw->value, expected) == 0){
    return kw;
  }
	return NULL;
}

Token *parser_keyword_match(const char *expected, Token *kw){
  if(kw->type != TOK_KEYWORD) return NULL;
  if(strcmp(kw->value, expected) == 0){
    return kw;
  }
	return NULL;
}



Token *parser_lookahead(Parser *parser){
	if(parser->next + 1 >= parser->num_tokens) return NULL;
	Token *la = &parser->tokens[parser->next + 1];
	return la;
}

int parser_eat_stmt_end(Parser *parser){
	if(parser_done(parser))                             return 1;
	if(parser_eat(TOK_NL, parser))                      return 1;
	if(parser->tokens[parser->next].type == TOK_RCURLY) return 1;
	return 0;
}



AST *ast_make_string(Arena *pa, size_t len){
	AST *expr = ast_alloc(pa, AST_LITERAL);
	expr->statement_type       = STATEMENT_EXPR;
	expr->as.literal.value.str = arena_alloc(pa, len + 1);
	expr->as.literal.valueType = VALUE_STRING;
	return expr;
}

AST *ast_make_number(Arena *pa, double number){
	AST *expr = ast_alloc(pa, AST_LITERAL);
	expr->statement_type          = STATEMENT_EXPR;
	expr->as.literal.value.number = number;
	expr->as.literal.valueType    = VALUE_NUMBER;
	return expr;
}

AST *ast_make_boolean(Arena *pa, bool boolean){
	AST *expr = ast_alloc(pa, AST_LITERAL);
	expr->statement_type           = STATEMENT_EXPR;
	expr->as.literal.value.boolean = boolean;
	expr->as.literal.valueType     = VALUE_BOOLEAN;
	return expr;
}


AST *ast_make_id(Arena *pa, size_t len){
	AST *expr = ast_alloc(pa, AST_ID);
	expr->statement_type       = STATEMENT_EXPR;
	expr->as.literal.value.id  = arena_alloc(pa, len + 1);
	expr->as.literal.valueType = VALUE_ID;
	return expr;
}

AST *ast_make_id_from_cstr(Arena *pa, const char *cstr){
	AST *expr = ast_alloc(pa, AST_ID);
	expr->statement_type       = STATEMENT_EXPR;
	expr->as.literal.value.id  = cstr_clone(pa, cstr);
	expr->as.literal.valueType = VALUE_ID;
	return expr;
}

AST *ast_make_param(Arena *pa, const char *id){
	AST *param                    = ast_alloc(pa, AST_PARAM);
  size_t len                    = strlen(id);
	param->statement_type         = STATEMENT_EXPR;
	param->as.param.id            = arena_alloc(pa, len + 1);
	param->as.param.default_value = NULL;
  memcpy(param->as.param.id, id, len);
  param->as.param.id[len] = '\0';
	return param;
}


AST *ast_make_indexing(Arena *pa){
	AST *expr = ast_alloc(pa, AST_INDEXING);
	expr->statement_type     = STATEMENT_EXPR;
	expr->as.indexing.target = NULL;
	expr->as.indexing.first  = NULL;
	return expr;
}

AST *ast_make_call(Arena *pa){
	AST *expr = ast_alloc(pa, AST_CALL);
	expr->statement_type        = STATEMENT_EXPR;
	expr->as.call.num_arguments = 0;
	expr->as.call.num_kwargs    = 0;
	expr->as.call.callee        = NULL;
	expr->as.call.first_arg     = NULL;
	return expr;
}


AST *ast_make_array(Arena *pa){
	AST *array = ast_alloc(pa, AST_ARRAY);
	array->statement_type = STATEMENT_EXPR;
	array->as.array.first = NULL;
	array->as.array.size  = 0;
	return array;
}

AST *ast_make_row(Arena *pa){
	AST *row = ast_alloc(pa, AST_ROW);
	row->statement_type = STATEMENT_EXPR;
	row->as.row.first = NULL;
	row->as.row.size  = 0;
	return row;
}

AST *ast_make_tuple(Arena *pa){
	AST *tuple = ast_alloc(pa, AST_TUPLE);
	tuple->statement_type = STATEMENT_EXPR;
	tuple->as.tuple.first = NULL;
	tuple->as.tuple.size  = 0;
	return tuple;
}

AST *ast_make_fn_call(Arena *pa, const char *fn_name){
	AST *fn_call = ast_alloc(pa, AST_FN_CALL);
	fn_call->statement_type           = STATEMENT_EXPR;
	fn_call->as.fn_call.num_arguments = 0;
	fn_call->as.fn_call.num_kwargs    = 0;
	fn_call->as.fn_call.fn_name       = arena_alloc(pa, strlen(fn_name) + 1);
	fn_call->as.fn_call.first_arg     = NULL;
	strcpy(fn_call->as.fn_call.fn_name, fn_name);
	return fn_call;
}

AST *ast_make_unop(Arena *pa, OpType op){
	AST *unop = ast_alloc(pa, AST_UNARY_OP); 
	unop->statement_type = STATEMENT_EXPR;
	unop->as.unop.op     = op;
	unop->as.unop.arg    = NULL;
	return unop;
}


AST *ast_make_binop(Arena *pa, OpType op){
	AST *binop = ast_alloc(pa, AST_BINARY_OP); 
	binop->statement_type = STATEMENT_EXPR;
	binop->as.binop.left  = NULL;
	binop->as.binop.right = NULL;
	binop->as.binop.op    = op;
	return binop;
}

AST *ast_make_postfix(Arena *pa,  char *op){
	AST *posfix_op                   = ast_alloc(pa, AST_POSTFIX_OP);
	posfix_op->statement_type        = STATEMENT_EXPR;
	posfix_op->as.postfix_op.target  = NULL;
	size_t len                       = strlen(op);
	posfix_op->as.postfix_op.op      = arena_alloc(pa, len + 1);
	strcpy(posfix_op->as.postfix_op.op, op);
	posfix_op->as.postfix_op.op[len] = '\0';
	return posfix_op;
}


AST *ast_make_statement(Arena *pa, StatementType type){
	AST *stmt            = ast_alloc(pa, AST_STATEMENT);
	stmt->statement_type = type;
	return stmt;
}

AST *ast_make_statement_list(Arena *pa){
	AST *stmt_list                     = ast_alloc(pa, AST_STATEMENT_LIST);
	stmt_list->as.statement_list.count = 0;
	return stmt_list;
}

AST *ast_make_kwarg(Arena *pa, const char *kwarg){
	size_t len                  = strlen(kwarg);
	char *kwarg_str             = arena_alloc(pa, len + 1);
	AST *call_arg               = ast_alloc(pa, AST_KWARG);
	call_arg->as.call_arg.name  = kwarg_str;
	call_arg->as.call_arg.value = NULL;
	memcpy(kwarg_str, kwarg, len);
	kwarg_str[len] = '\0';
	return call_arg;
}

AST *ast_make_slice(Arena *pa){
	AST *slice = ast_alloc(pa, AST_SLICE);
	slice->statement_type = STATEMENT_EXPR;
	slice->as.slice.start = NULL;
	slice->as.slice.stop  = NULL;
	return slice;
}

bool count_call_args(AST *list, size_t *argc, size_t *kwargc){
	bool has_seen_kwarg = false;
	for(AST *arg = list; arg != NULL; arg = arg->next){
		if(arg->type == AST_KWARG){
			has_seen_kwarg = true;
			(*kwargc)++;
			continue;
		}
		if(has_seen_kwarg) return false;
		(*argc)++;
	}
	return true;
}


AST *parse_expression(Arena *pa, AST *parent, Parser *parser); // Forward declaration
AST *parse_term(Arena *pa, AST *parent, Parser *parser);
AST *parse_unary(Arena *pa, AST *parent, Parser *parser);
AST *parse_expo(Arena *pa, AST *parent, Parser *parser);
AST *parse_postfix(Arena *pa, AST *parent, Parser *parser);
AST *parse_primary(Arena *pa, AST *parent, Parser *parser);
AST *parse_array(Arena *pa, AST *parent, Parser *parser);
AST *parse_statement_list(Arena *pa, AST *program_node, Parser *parser);

AST *parse_row_tail(Arena *pa, AST *parent, Parser *parser){
	size_t save = parser->next;

	if(parser_eat(TOK_COMMA, parser) == NULL) return NULL;
	// Trailing comma, as in [1, 2, 3,]: keep the comma consumed, end the row
	if(!parser_done(parser) && parser_peek(parser)->type == TOK_RBRACKET) return NULL;
	AST *expr = parse_expression(pa, parent, parser);
	if(!expr){
		parser->next = save;
		return NULL;
	}

	AST *tail = parse_row_tail(pa, parent, parser);
	if(tail) expr->next = tail;

	return expr;
}

AST *parse_row(Arena *pa, AST *parent, Parser *parser){
	AST *row    = ast_make_row(pa);

	AST *expr   = parse_expression(pa, parent, parser);
	if(!expr) return NULL;

	// parse_row_tail restores the position itself when it fails
	AST *tail = parse_row_tail(pa, parent, parser);

	row->as.row.first = expr;
	expr->next        = tail;

	return row;
}

AST *parse_array_tail(Arena *pa, AST *parent, Parser *parser){
	size_t save = parser->next;
	if(parser_eat(TOK_SEMI, parser) == NULL) return NULL;

	AST *row = parse_row(pa, parent, parser);
	if(!row){
		parser->next = save;
		return NULL;
	}

	save = parser->next;
	AST *tail = parse_array_tail(pa, parent, parser);
	if(!tail) parser->next = save;

	row->next = tail;
	return row;
}

AST *parse_array(Arena *pa, AST *parent, Parser *parser){
	if(parser_eat(TOK_LBRACKET, parser) == NULL) return NULL;
	AST *array = ast_make_array(pa);
	if(!parser_done(parser) && parser_peek(parser)->type == TOK_RBRACKET){
		if(parser_eat(TOK_RBRACKET, parser) == NULL) return NULL;
		return array;
	}

	AST *row = parse_row(pa, parent, parser);
	if(row == NULL) return NULL;

	AST *tail = parse_array_tail(pa, parent, parser);
	array->as.array.first = row;
	row->next             = tail;

	if(parser_eat(TOK_RBRACKET, parser) == NULL) return NULL;
	return array;
}

AST *parse_index_list(Arena *pa, AST *parent, Parser *parser);
AST *parse_call_args_list(Arena *pa, AST *parent, Parser *parser);
AST *parse_fn_call(Arena *pa, AST *parent, Parser *parser){
    Token *name = parser_eat(TOK_ID, parser);
    if(!name) return NULL;
		if(parser_eat(TOK_LPAREN, parser) == NULL) return NULL;
		AST *args_list = parse_call_args_list(pa, parent, parser);
		if(parser_eat(TOK_RPAREN, parser) == NULL) return NULL;

		size_t argc   = 0;
		size_t kwargc = 0;
		AST *fn_call = ast_make_fn_call(pa, name->value);
		if(!count_call_args(args_list, &argc, &kwargc)){
			parser_error(parser, name - parser->tokens, "positional argument after keyword argument");
			return NULL;
		}

		fn_call->as.fn_call.num_arguments = argc;
		fn_call->as.fn_call.num_kwargs    = kwargc;
		fn_call->as.fn_call.first_arg     = args_list;
		return fn_call;
}

AST *parse_number(Arena *pa, AST *parent, Parser *parser) {
    Token *current = NULL;
		if((current = parser_eat(TOK_NUMBER, parser)) == NULL) return NULL;
		AST *expr = ast_make_number(pa, atof(current->value));
		expr->parent = parent;
		return expr;
}

AST *parse_boolean(Arena *pa, AST *parent, Parser *parser) {
    Token *current = NULL;
		size_t save = parser->next;
		if(
				(parser->next = save, current = parser_eat(TOK_TRUE, parser)) ||
				(parser->next = save, current = parser_eat(TOK_FALSE, parser))
			)
		{
			AST *boolean = ast_make_boolean(pa, current->type == TOK_TRUE ? true : false);
			return boolean;
		}
		return NULL;
}


AST *parse_id(Arena *pa, AST *parent, Parser *parser) {
    Token *current = NULL;
		if((current = parser_eat(TOK_ID, parser)) == NULL) return NULL;
    size_t len = strlen(current->value);
		AST *id    = ast_make_id(pa, len);
    strcpy(id->as.literal.value.id, current->value);
		id->parent = parent;
		return id;
}

AST *parse_slice_stop(Arena *pa, AST *parent, Parser *parser){
	size_t save = parser->next;
	AST *expr = parse_expression(pa, parent, parser);
	if(expr) return expr;

	parser->next = save;
	return NULL;
}

AST *parse_index_tail(Arena *pa, AST *parent, Parser *parser, AST *start){
	// eps: no colon, just an expression
	if(!parser_eat(TOK_COLON, parser)) return start;

	// ":" SLICE_STOP
	AST *slice            = ast_make_slice(pa);
	slice->as.slice.start = start;
	slice->as.slice.stop  = parse_slice_stop(pa, parent, parser);
	return slice;
}

AST *parse_index_expr(Arena *pa, AST *parent, Parser *parser){
	AST *expr = parse_expression(pa, parent, parser);
	if(!expr) return NULL;
	return parse_index_tail(pa, parent, parser, expr);
}

AST *parse_index_begin_slice(Arena *pa, AST *parent, Parser *parser){
	if(!parser_eat(TOK_COLON, parser)) return NULL;
	AST *slice = ast_make_slice(pa);
	slice->as.slice.start = NULL;
	slice->as.slice.stop  = parse_slice_stop(pa, parent, parser);
	return slice;
}

AST *parse_index(Arena *pa, AST *parent, Parser *parser){
	size_t save = parser->next;
	AST *index = NULL;
	if(
			(parser->next = save, index = parse_index_expr(pa, parent, parser)) ||
			(parser->next = save, index = parse_index_begin_slice(pa, parent, parser))
		)
	{
		return index;
	}
	return NULL;
}


AST *parse_index_list_tail(Arena *pa, AST *parent, Parser *parser){
	if(!parser_eat(TOK_COMMA, parser)) return NULL;
	return parse_index_list(pa, parent, parser);
}

AST *parse_index_list(Arena *pa, AST *parent, Parser *parser){
	AST *first = parse_index(pa, parent, parser);
	if(first == NULL) return NULL;
	AST *tail   = parse_index_list_tail(pa, parent, parser);
	first->next = tail;
	return first;
}


// CALL_ARGS_LIST  = CALL_ARG CALL_ARGS_TAIL
//                 | eps
//
// CALL_ARGS_TAIL  = "," CALL_ARG CALL_ARGS_TAIL
//                 | eps
//
// CALL_ARG        = id "=" EXPRESSION
//                 | EXPRESSION

AST *parse_kwarg(Arena *pa, AST *parent, Parser *parser){
	Token *id = parser_eat(TOK_ID, parser);
	if(!id) return NULL;
	if(parser_eat(TOK_EQ, parser) == NULL) return NULL;
	AST *expr                 = parse_expression(pa, parent, parser);
	if(expr == NULL) return NULL;
	AST *kwarg                = ast_make_kwarg(pa, id->value);
	kwarg->as.call_arg.value  = expr;
	return kwarg;
}

AST *parse_call_arg(Arena *pa, AST *parent, Parser *parser){
	size_t save = parser->next;
	AST *arg    = NULL;

	if( 
			(parser->next = save, (arg = parse_kwarg(pa, parent, parser)) != NULL) ||
			(parser->next = save, (arg = parse_expression(pa, parent, parser)) != NULL)
		)
	{
		return arg;
	}
	parser->next = save;
	return NULL;
}

AST *parse_call_args_tail(Arena *pa, AST *parent, Parser *parser){ 
	if(parser_eat(TOK_COMMA, parser) == NULL) return NULL;
	AST *first = parse_call_arg(pa, parent, parser); // Restores parser if not successful
	if(first == NULL) return NULL;
	AST *tail   = parse_call_args_tail(pa, parent, parser); // Restores parser if not successful
	first->next = tail;
	return first;
}

AST *parse_call_args_list(Arena *pa, AST *parent, Parser *parser){ // This one allows for kwargs
	AST *first = parse_call_arg(pa, parent, parser); // Restores parser if not successful
	if(first == NULL) return NULL;
	AST *tail   = parse_call_args_tail(pa, parent, parser); // Restores parser if not successful
	first->next = tail;
	return first;
}

AST *parse_string(Arena *pa, AST *parent, Parser *parser) {
    Token *current = NULL;
		if((current = parser_eat(TOK_STRING, parser)) == NULL) return NULL;
    size_t len = strlen(current->value);
		AST *expr = ast_make_string(pa, len);
    strcpy(expr->as.literal.value.str, current->value);
		expr->parent = parent;
		return expr;
}


AST *parse_tuple_tail(Arena *pa, AST *parent, Parser *parser);
AST *parse_tuple_rest(Arena *pa, AST *parent, Parser *parser) {
    if(parser_eat(TOK_COMMA, parser) == NULL) return NULL;
    return parse_tuple_tail(pa, parent, parser);
}

AST *parse_tuple_tail(Arena *pa, AST *parent, Parser *parser) {
    size_t save = parser->next;
    AST *expr = NULL;
    if((expr = parse_expression(pa, parent, parser)) == NULL) {
        parser->next = save; // Restore cursor on epsilon!
        return NULL;
    }
    expr->next = parse_tuple_rest(pa, parent, parser);
    return expr;
}


AST *parse_tuple(Arena *pa, AST *parent, Parser *parser) {
    AST* head = NULL;
    if(parser_eat(TOK_LPAREN, parser) == NULL) return NULL;

    if((head = parse_expression(pa, parent, parser)) == NULL) return NULL;
    if(parser_eat(TOK_COMMA, parser) == NULL) return NULL;

    head->next = parse_tuple_tail(pa, parent, parser);

    if(parser_eat(TOK_RPAREN, parser) == NULL) return NULL;
    AST *tuple = ast_make_tuple(pa);
    tuple->as.tuple.first = head;

    size_t size = 0;
    for(AST *node = head; node != NULL; node = node->next) { size++; }
    tuple->as.tuple.size = size;
    return tuple;
}

AST *parse_paren_expr(Arena *pa, AST *parent, Parser *parser) {
    if(parser_eat(TOK_LPAREN, parser) == NULL) return NULL;
    AST *expr = parse_expression(pa, parent, parser);
    if(parser_eat(TOK_RPAREN, parser) == NULL) return NULL;
    return expr;
}

AST *parse_primary(Arena *pa, AST *parent, Parser *parser) {
  size_t save = parser->next;
  AST *primary = NULL;

  if(
      (parser->next = save, primary = parse_number(pa, parent, parser))     ||
      (parser->next = save, primary = parse_boolean(pa, parent, parser))    ||
      (parser->next = save, primary = parse_fn_call(pa, parent, parser))    ||
      (parser->next = save, primary = parse_id(pa, parent, parser))         ||
      (parser->next = save, primary = parse_string(pa, parent, parser))     ||
      (parser->next = save, primary = parse_array(pa, parent, parser))      ||
      (parser->next = save, primary = parse_tuple(pa, parent, parser))      ||
      (parser->next = save, primary = parse_paren_expr(pa, parent, parser))
    ){
    return primary;
  }
  return NULL;
}

AST *parse_term(Arena *pa, AST *parent, Parser *parser){
	AST *left = parse_unary(pa, parent, parser);
	if(!left) return NULL;
	while(!parser_done(parser) &&
			(parser_peek(parser)->type == TOK_MUL ||
			 parser_peek(parser)->type == TOK_MOD ||
			 parser_peek(parser)->type == TOK_AT  ||
			 parser_peek(parser)->type == TOK_DIV 
			 )
		)
	{
		Token *op_tok         = parser_eat(parser_peek(parser)->type, parser);
		if(!op_tok) return NULL;
		AST   *binop          = ast_make_binop(pa, op_from_tok(op_tok->type));
		AST   *right          = parse_unary(pa, parent, parser);
		if(!right)  return NULL;
		binop->as.binop.left  = left;
		binop->as.binop.right = right;
		left = binop;
	}
	return left;
}

AST *parse_unary(Arena *pa, AST *parent, Parser *parser){
  if(parser_peek(parser)->type == TOK_PLUS || parser_peek(parser)->type == TOK_MINUS){
    OpType op;

    if(parser_peek(parser)->type == TOK_PLUS)       op = OP_PLUS;
    else if(parser_peek(parser)->type == TOK_MINUS) op = OP_MINUS;
    else return NULL;

    parser->next++;

    AST *unop         = ast_make_unop(pa, op)  ;
    unop->as.unop.arg = parse_unary(pa, unop, parser);
		if(!unop->as.unop.arg) return NULL;

    return unop;
  }
  return parse_expo(pa, parent, parser);

}

AST *parse_expo(Arena *pa, AST *parent, Parser *parser){
	AST *postfix = parse_postfix(pa, parent, parser);
	if(!postfix) return NULL;
	if(!parser_done(parser) && parser_peek(parser)->type == TOK_CARET){
		Token *op_tok         = parser_eat(parser_peek(parser)->type, parser);
		if(!op_tok) return NULL;
		AST   *binop          = ast_make_binop(pa, op_from_tok(op_tok->type));
		AST   *right          = parse_unary(pa, parent, parser);
		if(!right)  return NULL;
		binop->as.binop.left  = postfix;
		binop->as.binop.right = right;
		return binop;
	}
	return postfix;
}


AST *parse_postfix_tail(Arena *pa, AST *parent, Parser *parser, AST *target);

AST *parse_postfix_tail_dot(Arena *pa, AST *parent, Parser *parser, AST *target){
	if(parser_eat(TOK_DOT, parser) == NULL) return NULL;
	AST *id = parse_id(pa, parent, parser);
	if(id == NULL) return NULL;
	AST *postfix = ast_make_postfix(pa, id->as.literal.value.id);
	postfix->as.postfix_op.target = target;
	return parse_postfix_tail(pa, parent, parser, postfix);
}
AST *parse_postfix_tail_lbrack(Arena *pa, AST *parent, Parser *parser, AST *target){
	if(parser_eat(TOK_LBRACKET, parser) == NULL) return NULL;
	AST *args_list = parse_index_list(pa, parent, parser);
	if(!args_list) return NULL;
	if(parser_eat(TOK_RBRACKET, parser) == NULL) return NULL;

	AST *indexing                = ast_make_indexing(pa);
	indexing->as.indexing.target = target;
	indexing->as.indexing.first  = args_list;
	return parse_postfix_tail(pa, parent, parser, indexing);
}
AST *parse_postfix_tail_lparen(Arena *pa, AST *parent, Parser *parser, AST *target){
	size_t save = parser->next;
	if(parser_eat(TOK_LPAREN, parser) == NULL) return NULL;
	AST *args_list = parse_call_args_list(pa, parent, parser);
	if(parser_eat(TOK_RPAREN, parser) == NULL) return NULL;

	size_t argc   = 0;
	size_t kwargc = 0;
	if(!count_call_args(args_list, &argc, &kwargc)){
		parser_error(parser, save, "positional argument after keyword argument");
		return NULL;
	}

	AST *call                   = ast_make_call(pa);
	call->as.call.num_arguments = argc;
	call->as.call.num_kwargs    = kwargc;
	call->as.call.first_arg     = args_list;
	call->as.call.callee        = target;
	return parse_postfix_tail(pa, parent, parser, call);
}

AST *parse_postfix_tail(Arena *pa, AST *parent, Parser *parser, AST *target){
	size_t save = parser->next;
	AST *tail = NULL;
	if(
		(parser->next = save, tail = parse_postfix_tail_dot(pa, parent, parser, target))    ||
		(parser->next = save, tail = parse_postfix_tail_lbrack(pa, parent, parser, target)) ||
		(parser->next = save, tail = parse_postfix_tail_lparen(pa, parent, parser, target))
		)
	{
		return tail;
	}
	parser->next = save;
	return target;
}

AST *parse_postfix(Arena *pa, AST *parent, Parser *parser){
	AST *primary = parse_primary(pa, parent, parser);
	if(!primary) return NULL;
	return parse_postfix_tail(pa, parent, parser, primary);
}

AST *parse_additive(Arena *pa, AST *parent, Parser *parser){
	AST *left = parse_term(pa, parent, parser);
	if(!left) return NULL;
	while(!parser_done(parser) && (
			parser_peek(parser)->type == TOK_PLUS ||
			parser_peek(parser)->type == TOK_MINUS)
		)
	{
		Token *op_tok         = parser_eat(parser_peek(parser)->type, parser);
		if(!op_tok) return NULL;
		AST   *binop          = ast_make_binop(pa, op_from_tok(op_tok->type));
		AST   *right          = parse_term(pa, parent, parser);
		if(!right)  return NULL;
		binop->as.binop.left  = left;
		binop->as.binop.right = right;
		left = binop;
	}
	return left;
}

AST *parse_comparison(Arena *pa, AST *parent, Parser *parser){
	AST *left = parse_additive(pa, parent, parser);
	if(!left) return NULL;
	while(!parser_done(parser) && (
			parser_peek(parser)->type == TOK_DBL_EQ ||
			parser_peek(parser)->type == TOK_NEQ    ||
			parser_peek(parser)->type == TOK_LT     ||
			parser_peek(parser)->type == TOK_GT     ||
			parser_peek(parser)->type == TOK_LEQ    ||
			parser_peek(parser)->type == TOK_GEQ)
		)
	{
		Token *op_tok         = parser_eat(parser_peek(parser)->type, parser);
		if(!op_tok) return NULL;
		OpType op_type        = op_tok->type == TOK_NEQ ? OP_DBL_EQ : op_from_tok(op_tok->type);
		AST   *binop          = ast_make_binop(pa, op_type);
		AST   *right          = parse_additive(pa, parent, parser);
		if(!right)  return NULL;
		binop->as.binop.left  = left;
		binop->as.binop.right = right;
		left = binop;

		// Desugar !=

		if(op_tok->type == TOK_NEQ){
			AST *unop = ast_make_unop(pa, OP_NOT);
			unop->as.unop.arg = binop;
			left = unop;
		}

	}
	return left;
}

AST *parse_not_expr(Arena *pa, AST *parent, Parser *parser){
  if(parser_peek(parser)->type == TOK_NOT){
		parser_eat(TOK_NOT, parser);
    OpType op = OP_NOT;

    AST *unop         = ast_make_unop(pa, op)  ;
    unop->as.unop.arg = parse_not_expr(pa, unop, parser);
		if(!unop->as.unop.arg) return NULL;

    return unop;
  }
  return parse_comparison(pa, parent, parser);
}

AST *parse_and_expr(Arena *pa, AST *parent, Parser *parser){
	AST *not_expr = parse_not_expr(pa, parent, parser);
	if(!not_expr) return NULL;
	while(!parser_done(parser) && ( parser_peek(parser)->type == TOK_AND))
	{
		Token *op_tok         = parser_eat(parser_peek(parser)->type, parser);
		if(!op_tok) return NULL;
		AST   *binop          = ast_make_binop(pa, op_from_tok(op_tok->type));
		AST   *right          = parse_and_expr(pa, parent, parser);
		if(!right)  return NULL;
		binop->as.binop.left  = not_expr;
		binop->as.binop.right = right;
		not_expr = binop;
	}
	return not_expr;
}


AST *parse_or_expr(Arena *pa, AST *parent, Parser *parser){
	AST *and_expr = parse_and_expr(pa, parent, parser);
	if(!and_expr) return NULL;
	while(!parser_done(parser) && ( parser_peek(parser)->type == TOK_OR))
	{
		Token *op_tok         = parser_eat(parser_peek(parser)->type, parser);
		if(!op_tok) return NULL;
		AST   *binop          = ast_make_binop(pa, op_from_tok(op_tok->type));
		AST   *right          = parse_or_expr(pa, parent, parser);
		if(!right)  return NULL;
		binop->as.binop.left  = and_expr;
		binop->as.binop.right = right;
		and_expr = binop;
	}
	return and_expr;
}


AST *parse_expression(Arena *pa, AST *parent, Parser *parser){
	return parse_or_expr(pa, parent, parser);
}

AST *parse_param(Arena *pa, AST *fn_def, Parser *parser){
  Token *id = NULL;
  if((id = parser_eat(TOK_ID, parser)) == NULL) return NULL;

  AST *param = ast_make_param(pa, id->value);

  if(parser_peek(parser)->type == TOK_EQ){
    parser_eat(TOK_EQ, parser); // Guaranteed to succeed
    AST *default_value = parse_expression(pa, fn_def, parser);
    if(default_value == NULL) return NULL;
    param->as.param.default_value = default_value;
  }

  return param;
}

AST *parse_params_tail(Arena *pa, AST *fn_def, Parser *parser){
  size_t save = parser->next;
  if(!parser_eat(TOK_COMMA, parser)) return NULL;
  AST *param = parse_param(pa, fn_def, parser);

  if(param == NULL) { parser->next = save; return NULL; }
  
  AST *tail = parse_params_tail(pa, fn_def, parser);
  param->next = tail;

  return param;
}

AST *parse_params(Arena *pa, AST *fn_def, Parser *parser){
  size_t save = parser->next;
  AST *first = parse_param(pa, fn_def, parser);
  if(first == NULL){
    parser->next = save;
    return NULL;
  }

  save = parser->next;
  AST *tail = parse_params_tail(pa, fn_def, parser);
  if(tail == NULL) parser->next = save;

  first->next = tail;


  return first;
}

AST *parse_block(Arena *pa, AST *parent, Parser *parser){
  if(parser_eat(TOK_LCURLY, parser) == NULL) return NULL;
  AST *list = parse_statement_list(pa, parent, parser);
	if(!list) return NULL;
  if(parser_eat(TOK_RCURLY, parser) == NULL) return NULL;
  return list;
}

AST *parse_unpack(Arena *pa, AST *parent, Parser *parser);
AST *parse_target(Arena *pa, AST *parent, Parser *parser){
	Token *id   = NULL;
	if((id = parser_eat(TOK_ID, parser))){ return ast_make_id_from_cstr(pa, id->value); }
	return parse_unpack(pa, parent, parser);
}

AST *parse_declaration(Arena *pa, AST *parent, Parser *parser){
	AST *decl   = ast_make_statement(pa, STATEMENT_DECL_ASSIGN);
	if(!parser_keyword_eat("let", parser)) return NULL;
	AST *target = parse_target(pa, parent, parser);
	if(!target) return NULL;
	if(!parser_eat(TOK_EQ, parser)) return NULL;
	AST *expr   = parse_expression(pa, decl, parser);
	if(!expr) return NULL;

	decl->as.statement.expr = expr;
	if(target->type == AST_ID){ decl->as.statement.dst = target->as.literal.value.id; }
	else{ decl->as.statement.targets = target; }

	if(!parser_eat_stmt_end(parser)) return NULL;
	return decl;
}

int parse_lvalue(Arena *pa, AST *parent, Parser *parser, AST *stmt){
	Token *id = NULL;
	if((id = parser_eat(TOK_ID, parser)) == NULL) return 0;

	size_t len                  = strlen(id->value);
	stmt->as.statement.dst      = arena_alloc(pa, len + 1);
	memcpy(stmt->as.statement.dst, id->value, len);
	stmt->as.statement.dst[len] = '\0';
	if(parser_eat(TOK_LBRACKET, parser) == NULL){
		return 1;
	}

	AST *index_list = parse_index_list(pa, stmt, parser);
	if(!index_list) return 0;
	if(parser_eat(TOK_RBRACKET, parser) == NULL) return 0;
	stmt->as.statement.tensor_indices = index_list;
	return 1;
}

Token *parse_assign_op(Arena *pa, AST *parent, Parser *parser){
	size_t save    = parser->next;
	Token *op = NULL;
	if(
			(parser->next = save, op = parser_eat(TOK_EQ, parser))       ||
			(parser->next = save, op = parser_eat(TOK_PLUS_EQ, parser))  ||
			(parser->next = save, op = parser_eat(TOK_MINUS_EQ, parser)) ||
			(parser->next = save, op = parser_eat(TOK_MUL_EQ, parser))   ||
			(parser->next = save, op = parser_eat(TOK_DIV_EQ, parser))   ||
			(parser->next = save, op = parser_eat(TOK_MOD_EQ, parser))   ||
			(parser->next = save, op = parser_eat(TOK_CARET_EQ, parser))
		)
	{
		return op;
	}
	return NULL;
}

AST *lvalue_as_expr(Arena *pa, AST *stmt){
	size_t len = strlen(stmt->as.statement.dst);
	AST *id = ast_make_id(pa, len);
	memcpy(id->as.literal.value.id, stmt->as.statement.dst, len);
	id->as.literal.value.id[len] = '\0';

	if(!stmt->as.statement.tensor_indices){ return id; }

	AST *indexing                = ast_make_indexing(pa);
	indexing->as.indexing.target = id;
	indexing->as.indexing.first  = stmt->as.statement.tensor_indices;
	return indexing;
}


AST *parse_assignment_lvalue(Arena *pa, AST *parent, Parser *parser){
	AST *stmt         = ast_make_statement(pa, STATEMENT_ASSIGN);
	int lvalue_ok     = parse_lvalue(pa, parent, parser, stmt);
	if(!lvalue_ok) return NULL;
	Token *assign_op  = parse_assign_op(pa, parent, parser);
	if(!assign_op) return NULL;
	AST *expression   = parse_expression(pa, stmt, parser);
	if(!expression) return NULL;

	stmt->as.statement.expr = expression;

	// Desugar op + assign:  lvalue op_assign expr -> lvalue = lvalue op expr
	if( assign_op->type != TOK_EQ)
	{
		OpType op = OP_PLUS;
		switch(assign_op->type){
			case TOK_PLUS_EQ:  op = OP_PLUS;  break;
			case TOK_MINUS_EQ: op = OP_MINUS; break;
			case TOK_MUL_EQ:   op = OP_MUL;   break;
			case TOK_DIV_EQ:   op = OP_DIV;   break;
			case TOK_MOD_EQ:   op = OP_MOD;   break;
			case TOK_CARET_EQ: op = OP_POW;   break;
			default: UNREACHABLE("compound assignment op");
		}
		AST *binop              = ast_make_binop(pa, op);
		binop->as.binop.left    = lvalue_as_expr(pa, stmt);
		binop->as.binop.op      = op;
		binop->as.binop.right   = stmt->as.statement.expr;
		stmt->as.statement.expr = binop;
	}

	if(!parser_eat_stmt_end(parser)) return NULL;
	return stmt;
}

AST *parse_unpack_tail(Arena *pa, AST *parent, Parser *parser){
	size_t save = parser->next;
	Token *id = NULL;
	if(!parser_eat(TOK_COMMA, parser)) return NULL;
	if((id = parser_eat(TOK_ID, parser)) == NULL){
		parser->next = save;
		return NULL;
	}
	AST *id_node  = ast_make_id_from_cstr(pa, id->value);
	id_node->next = parse_unpack_tail(pa, parent, parser);
	return id_node;
}

AST *parse_unpack(Arena *pa, AST *parent, Parser *parser){
	Token *id1 = NULL;
	Token *id2 = NULL;
	if(!parser_eat(TOK_LPAREN, parser)) return NULL;
	if((id1 = parser_eat(TOK_ID, parser)) == NULL) return NULL;
	if(!parser_eat(TOK_COMMA, parser)) return NULL;
	if((id2 = parser_eat(TOK_ID, parser)) == NULL) return NULL;

	AST *tuple    = ast_make_tuple(pa);
	AST *id1_node = ast_make_id_from_cstr(pa, id1->value);
	AST *id2_node = ast_make_id_from_cstr(pa, id2->value);

	tuple->as.tuple.first = id1_node;
	id1_node->next        = id2_node;

	AST *tail = parse_unpack_tail(pa, parent, parser); // OK to be NULL
																										 
	id2_node->next = tail;

	if(!parser_eat(TOK_RPAREN, parser)) return NULL;

	size_t size = 0;
	for(AST *node = tuple->as.tuple.first; node != NULL; node = node->next) size++;

	tuple->as.tuple.size = size;
	return tuple;
}


AST *parse_assignment_unpack(Arena *pa, AST *parent, Parser *parser){
	AST *stmt   = ast_make_statement(pa, STATEMENT_ASSIGN);
	AST *target = parse_unpack(pa, parent, parser);
	if(!target) return NULL;
	if(!parser_eat(TOK_EQ, parser)) return NULL;
	AST *expr   = parse_expression(pa, stmt, parser);
	if(!expr) return NULL;

	stmt->as.statement.expr    = expr;
	stmt->as.statement.targets = target;

	if(!parser_eat_stmt_end(parser)) return NULL;
	return stmt;
}

AST *parse_assignment(Arena *pa, AST *parent, Parser *parser){
	size_t save = parser->next;
	AST *assign = NULL;
	if(
			(parser->next = save, assign = parse_assignment_lvalue(pa, parent, parser)) ||
			(parser->next = save, assign = parse_assignment_unpack(pa, parent, parser))
		)
	{ return assign; }
	return NULL;
}

AST *parse_while_stmt(Arena *pa, AST *parent, Parser *parser){
  if(parser_keyword_eat("while", parser) == NULL) return NULL;

  AST *stmt   = ast_make_statement(pa, STATEMENT_WHILE);
  AST *expr   = parse_expression(pa, stmt, parser);
  if(!expr) return NULL;

  AST *block  = parse_block(pa, stmt, parser);
  if(!block)  return NULL;

  stmt->as.while_stmt.expr  = expr;
  stmt->as.while_stmt.block = block;

  if(!parser_eat_stmt_end(parser)) return NULL;
  return stmt;
}
AST *parse_for_stmt(Arena *pa, AST *parent, Parser *parser){
  if(parser_keyword_eat("for", parser) == NULL) return NULL;

  AST *stmt   = ast_make_statement(pa, STATEMENT_FOR);

  AST *id     = parse_id(pa, parent, parser);
  if(!id) return NULL;

  if(parser_keyword_eat("in", parser) == NULL) return NULL;

  AST *expr   = parse_expression(pa, stmt, parser);
  if(!expr) return NULL;

  AST *block  = parse_block(pa, stmt, parser);
  if(!block)  return NULL;

  stmt->as.for_stmt.id    = id;
  stmt->as.for_stmt.expr  = expr;
  stmt->as.for_stmt.block = block;

  if(!parser_eat_stmt_end(parser)) return NULL;
  return stmt;
}

AST *parse_if_stmt(Arena *pa, AST *parent, Parser *parser){
    if(parser_keyword_eat("if", parser)) {
      AST *stmt                     = ast_make_statement(pa, STATEMENT_IF);
      AST *condition                = parse_expression(pa, stmt, parser);
      AST *if_block                 = parse_block(pa, stmt, parser);

			if(!condition) return NULL;
			if(!if_block)  return NULL;

      stmt->as.if_stmt.condition    = condition;
      stmt->as.if_stmt.if_block     = if_block;
      stmt->as.if_stmt.else_is_elif = 0;

      AST *current = stmt;
      Token *tok   = NULL;

      while((tok = parser_peek(parser)) && 
          parser_keyword_match("elif", tok))
      {
        parser_eat(TOK_KEYWORD, parser);

        AST *elif_stmt                   = ast_make_statement(pa, STATEMENT_IF);
        elif_stmt->parent                = current;

				AST *elif_condition              = parse_expression(pa, elif_stmt, parser);
				AST *elif_block                  = parse_block(pa, elif_stmt, parser);

				if(!elif_condition) return NULL;
				if(!elif_block)     return NULL;

        elif_stmt->as.if_stmt.condition  = elif_condition;
        elif_stmt->as.if_stmt.if_block   = elif_block;

        current->as.if_stmt.else_block   = elif_stmt;
        current->as.if_stmt.else_is_elif = 1;
        current                          = elif_stmt;

      }

			if((tok = parser_peek(parser)) && 
					parser_keyword_match("else", tok))
			{
        parser_eat(TOK_KEYWORD, parser);
				AST *else_block                  = parse_block(pa, stmt, parser);

				if(!else_block) return NULL;

        current->as.if_stmt.else_block   = else_block;
        current->as.if_stmt.else_is_elif = 0;
      }

			if(!parser_eat_stmt_end(parser)) return NULL;
      return stmt;
    }
    return NULL;
}

AST *parse_return_stmt(Arena *pa, AST *parent, Parser *parser){
    if(parser_keyword_eat("return", parser)) {
			size_t save             = parser->next;
      AST *stmt               = ast_make_statement(pa, STATEMENT_RETURN);
      AST *expr               = parse_expression(pa, stmt, parser);
			if(!expr) parser->next  = save;
			stmt->as.statement.expr = expr;
			if(!parser_eat_stmt_end(parser)) return NULL;
      return stmt;
    }
    return NULL;
}

AST *parse_continue_stmt(Arena *pa, AST *parent, Parser *parser){
    if(parser_keyword_eat("continue", parser)) {
      AST *stmt = ast_make_statement(pa, STATEMENT_CONTINUE);
			if(!parser_eat_stmt_end(parser)) return NULL;
      return stmt;
    }
    return NULL;
}

AST *parse_break_stmt(Arena *pa, AST *parent, Parser *parser){
    if(parser_keyword_eat("break", parser)) {
      AST *stmt = ast_make_statement(pa, STATEMENT_BREAK);
			if(!parser_eat_stmt_end(parser)) return NULL;
      return stmt;
    }
    return NULL;
}


AST *parse_fn_def(Arena *pa, AST *parent, Parser *parser){
  if(parser_keyword_eat("fn", parser) == NULL) return NULL;
  Token *id = NULL;

  AST *stmt = ast_make_statement(pa, STATEMENT_FUNCTION_DEF);
  if((id = parser_eat(TOK_ID, parser)) == NULL) return NULL;

  if(!parser_eat(TOK_LPAREN, parser)) return NULL;

  size_t len              = strlen(id->value);
  stmt->as.fn_def.id      = arena_alloc(pa, len + 1);
  strcpy(stmt->as.fn_def.id, id->value);

  stmt->as.fn_def.id[len] = '\0';
  stmt->as.fn_def.params  = parse_params(pa, stmt, parser);

  size_t num_args = 0;
  for(AST *node = stmt->as.fn_def.params; node != NULL; node = node->next) num_args ++;
  stmt->as.fn_def.num_args = num_args;

  // Check if all args with default values follow those without them
  // e.g. we can't have f(x=3, y)
  bool seen_default = false;
  for(AST *node = stmt->as.fn_def.params; node != NULL; node = node->next){
    if(node->as.param.default_value) seen_default = true;
    else if(seen_default){
      size_t at = id - parser->tokens;
      parser_error(parser, at, "parameter without a default after one with a default");
      return NULL;
    }
  }

  if(!parser_eat(TOK_RPAREN, parser)) return NULL;

	AST *block = parse_block(pa, stmt, parser);
	if(!block) return NULL;
  stmt->as.fn_def.block = block;

	if(!parser_eat_stmt_end(parser)) return NULL;
  return stmt;
}

AST *parse_expr_stmt(Arena *pa, AST *parent, Parser *parser){
  AST *expr = parse_expression(pa, parent, parser);
  if(expr == NULL) return NULL;
	if(!parser_eat_stmt_end(parser)) return NULL;
  return expr;
}

AST *parse_statement(Arena *pa, AST *parent, Parser *parser){
  size_t save = parser->next;
  AST *stmt = NULL;

  if(
      (parser->next = save, (stmt = parse_declaration(pa, parent, parser)))   ||
      (parser->next = save, (stmt = parse_assignment(pa, parent, parser)))    ||
      (parser->next = save, (stmt = parse_return_stmt(pa, parent, parser)))   ||
      (parser->next = save, (stmt = parse_continue_stmt(pa, parent, parser))) ||
      (parser->next = save, (stmt = parse_break_stmt(pa, parent, parser)))    ||
      (parser->next = save, (stmt = parse_while_stmt(pa, parent, parser)))    ||
      (parser->next = save, (stmt = parse_for_stmt(pa, parent, parser)))      ||
      (parser->next = save, (stmt = parse_if_stmt(pa, parent, parser)))       ||
      (parser->next = save, (stmt = parse_fn_def(pa, parent, parser)))        ||
      (parser->next = save, (stmt = parse_expr_stmt(pa, parent, parser)))
    ) return stmt;

  return NULL;
}

AST *parse_statement_list(Arena *pa, AST *parent, Parser *parser){
	AST *stmt_list = ast_make_statement_list(pa);
	AST *tail = NULL;

  while(!parser_done(parser))
  {

    while(!parser_done(parser) && parser_peek(parser)->type == TOK_NL) {
      parser_eat(TOK_NL, parser);
    }

    if(parser_done(parser) || parser_peek(parser)->type == TOK_RCURLY) {
      break;
    }

    size_t before = parser->next;

    AST *stmt = parse_statement(pa, parent, parser);

    if (stmt == NULL || parser->next == before) {
      return NULL;
    }

    stmt->parent = parent;

    if (tail) tail->next = stmt;
    else stmt_list->as.statement_list.first = stmt;
		stmt_list->as.statement_list.count++;

    tail = stmt;
  }

	return stmt_list;
}


typedef enum {
	PARSE_OK,
	PARSE_ERROR,
	PARSE_INCOMPLETE
} ParseResult;

void report_parse_error(const char *source, Token *tokens, Parser *parser){

	Token furthest = tokens[parser->furthest];
	Token at       = parser->message ? tokens[parser->message_at] : furthest;
	size_t line    = at.line;

	// Calculate column
	size_t start = at.offset;
	while(start > 0 && source[start - 1] != '\n') start--;
	size_t col = at.offset - start + 1;

	if(parser->message){
		fprintf(stderr, "line %zu, col %zu: %s\n", line, col, parser->message);
	}else{
		fprintf(stderr, "line %zu, col %zu: unexpected %s\n", line, col, TOKEN_NAMES[furthest.type]);
	}
}


ParseResult parse_tokens(Arena *pa, AST *ast, Parser *parser, Token *tokens, size_t num_tokens){
	ast->parent = NULL;
	ast->type = AST_PROGRAM;

	parser->num_tokens = num_tokens;
	parser->tokens     = tokens;
	parser->next       = 0;
	parser->furthest   = 0;
	parser->expected   = 0;
	parser->message    = NULL;
	parser->message_at = 0;

	AST *list = parse_statement_list(pa, ast, parser);
	ast->as.program.statement_list = list;

	// A statement that fails by walking into EOF leaves the parser on TOK_EOF,
	// so parser_done() is true even though nothing was parsed. That is an
	// incomplete input (unclosed paren, bracket, ...), not a successful program.
	if(list != NULL && parser_done(parser)) return PARSE_OK;
	if(parser->furthest < parser->num_tokens
			&& tokens[parser->furthest].type == TOK_EOF){
		return PARSE_INCOMPLETE;
	}
	return PARSE_ERROR;
}

void fill_indent(size_t level, char *buf){
	size_t indent_size = 2;
	size_t total_spaces = indent_size * level;
	for(size_t i = 0; i < total_spaces; i++){
		buf[i] = ' ';
	}
	buf[total_spaces] = '\0';
}

void ast_print(AST *ast, int level){
	char buf[256];
	fill_indent(level, buf);
	switch(ast->type){
		case AST_PROGRAM:
			{
				printf("%sPROGRAM:\n", buf);
				AST *stmt = ast->as.program.statement_list;
				while(stmt != NULL){
					ast_print(stmt, level + 1);
					stmt = stmt->next;
				}
				break;
			}
		case AST_STATEMENT_LIST:
			{
				printf("%sSTMT_LIST:\n", buf);
        for(
            AST* node = ast->as.statement_list.first;
            node != NULL;
            node = node->next
          )
        {
					ast_print(node, level + 1);
        }
				break;
			}
		case AST_STATEMENT:
			{
        if(ast->statement_type == STATEMENT_FUNCTION_DEF){
          printf("%sFN_DEF: %s\n", buf, ast->as.fn_def.id);
          for(AST *node = ast->as.fn_def.params; node != NULL; node = node->next){
            ast_print(node, level + 1);
          }
          ast_print(ast->as.fn_def.block, level + 1);
          break;
        }
        if(ast->statement_type == STATEMENT_IF){
          printf("%sIF:\n", buf);
          ast_print(ast->as.if_stmt.condition, level + 1);
          if(ast->as.if_stmt.if_block) {
            printf("%sIF_BLOCK:\n", buf);
            ast_print(ast->as.if_stmt.if_block, level + 1);
          }
          if(ast->as.if_stmt.else_block){
            printf("%s%s:\n", buf, ast->as.if_stmt.else_is_elif ? "ELIF" : "ELSE");
            ast_print(ast->as.if_stmt.else_block, level + 1);
          }
          break;
        }
        if(ast->statement_type == STATEMENT_FOR){
          printf("%sFOR: %s\n", buf, ast->as.for_stmt.id->as.literal.value.id);
          fill_indent(level + 1, buf);
          printf("%sIN:\n", buf);
          ast_print(ast->as.for_stmt.expr, level + 2);
          ast_print(ast->as.for_stmt.block, level + 1);
          break;
        }
        if(ast->statement_type == STATEMENT_WHILE){
          printf("%sWHILE:\n", buf);
          ast_print(ast->as.while_stmt.expr, level + 1);
          ast_print(ast->as.while_stmt.block, level + 1);
          break;
        }
        if(ast->statement_type == STATEMENT_RETURN){
          printf("%sRETURN:\n", buf);
          if(ast->as.statement.expr) ast_print(ast->as.statement.expr, level + 1);
          break;
        }
        if(ast->statement_type == STATEMENT_BREAK){
          printf("%sBREAK\n", buf);
          break;
        }
        if(ast->statement_type == STATEMENT_CONTINUE){
          printf("%sCONTINUE\n", buf);
          break;
        }
				// Assignments
				printf("%sSTMT:\n", buf);
				fill_indent(level + 1, buf);
				if(ast->as.statement.targets){
					printf("%sSRC:\n", buf); 
					ast_print(ast->as.statement.targets, level + 2);
				}
				if(ast->as.statement.dst){ printf("%sSRC:  %s\n", buf, ast->as.statement.dst); }
				if(ast->as.statement.tensor_indices){
					printf("%sINDICES:\n", buf);
					for(AST *idx = ast->as.statement.tensor_indices;
							idx != NULL;
							idx = idx->next
							){
						ast_print(idx, level + 2);
					}
				}
				printf("%sEXP:\n", buf);
				ast_print(ast->as.statement.expr, level + 2);
				break;
			}
		case AST_ARRAY:
			{
				printf("%sARRAY:\n", buf);
        for(
            AST* node = ast->as.array.first;
            node != NULL;
            node = node->next
          )
        {
					ast_print(node, level + 1);
        }
				break;
			}
		case AST_ROW:
			{
				printf("%sROW:\n", buf);
        for(
            AST* node = ast->as.row.first;
            node != NULL;
            node = node->next
          )
        {
					ast_print(node, level + 1);
        }
				break;
			}
		case AST_ID:
			{
        printf("%sID: %s\n", buf, ast->as.literal.value.id);
				break;
			}
		case AST_SLICE:
			{
        printf("%sSLICE:\n", buf);
				fill_indent(level + 1, buf);
        printf("%sSTART:%s\n", buf, ast->as.slice.start ? "" : " (none)");
				if(ast->as.slice.start) ast_print(ast->as.slice.start, level  + 2);
        printf("%sSTOP:%s\n", buf, ast->as.slice.stop ? "" : " (none)");
				if(ast->as.slice.stop) ast_print(ast->as.slice.stop, level  + 2);
				break;
			}
		case AST_PARAM:
			{
        printf("%sPARAM: %s\n", buf, ast->as.param.id);
        if(ast->as.param.default_value != NULL){
          fill_indent(level + 1, buf);
          printf("%sDEFAULT:\n", buf);
          ast_print(ast->as.param.default_value, level + 2);
        }
				break;
			}
		case AST_LITERAL:
			{
				if(ast->as.literal.valueType == VALUE_STRING){
					printf("%sLIT: %s\n", buf, ast->as.literal.value.str);
				} else if(ast->as.literal.valueType == VALUE_NUMBER){
					printf("%sLIT: %.2f\n", buf, ast->as.literal.value.number);
				} else if(ast->as.literal.valueType == VALUE_BOOLEAN){
					printf("%sLIT: %s\n", buf, ast->as.literal.value.boolean ? "true" : "false");
				}
				break;
			}
		case AST_TUPLE:
			{
				printf("%sTUPLE[%zu]:\n", buf, ast->as.tuple.size);
        for(
            AST* node = ast->as.tuple.first;
            node != NULL;
            node = node->next
          )
        {
					ast_print(node, level + 1);
        }
				break;
			}
		case AST_INDEXING:
			{
				printf("%sINDEXING:\n", buf);
				fill_indent(level + 1, buf);
				printf("%sTARGET:\n", buf);
				ast_print(ast->as.indexing.target, level + 2);
				printf("%sINDICES:\n", buf);
				for(AST *node = ast->as.indexing.first;
						node != NULL;
						node = node->next
						)
				{
					ast_print(node, level + 2);
				}
				break;
			}
		case AST_FN_CALL:
			{
				printf("%sFN[%s]:\n", buf, ast->as.fn_call.fn_name);
				AST *arg = ast->as.fn_call.first_arg;
				while(arg != NULL){
					ast_print(arg, level + 1);
					arg = arg->next;
				}
				break;
			}
		case AST_CALL:
			{
				printf("%sCALL:\n", buf);
				AST *arg = ast->as.call.first_arg;
				while(arg != NULL){
					ast_print(arg, level + 1);
					arg = arg->next;
				}
				break;
			}
		case AST_KWARG:
			{
        printf("%sKWARG: %s\n", buf, ast->as.call_arg.name);
				ast_print(ast->as.call_arg.value, level + 1);
				break;
			}
		case AST_BINARY_OP:
			{
				char opBuf[128];
				op_type_repr(ast->as.binop.op, opBuf);
				printf("%sBINOP[%s]:\n", buf, opBuf);
				fill_indent(level + 1, buf);
				printf("%sLEFT:\n", buf);
				ast_print(ast->as.binop.left, level + 2);
				fill_indent(level + 1, buf);
				printf("%sRIGHT:\n", buf);
				ast_print(ast->as.binop.right, level + 2);
				break;
			}
		case AST_UNARY_OP:
			{
				char opBuf[128];
				op_type_repr(ast->as.unop.op, opBuf);
				printf("%sUNOP[%s]:\n", buf, opBuf);
				ast_print(ast->as.unop.arg, level + 1);
				break;
			}
		// Never built by the parser. Listed instead of a default case,
		// so -Wswitch still flags any new node type that isn't printed
		case AST_NODE_TYPE_COUNT:
			printf("%s<node type %d>\n", buf, ast->type);
			break;
		case AST_POSTFIX_OP:
			{
				printf("%sPOSTFIX[%s]:\n", buf, ast->as.postfix_op.op);
				fill_indent(level + 1, buf);
				printf("%sTARGET:\n", buf);
				ast_print(ast->as.postfix_op.target, level + 2);
				break;
			}
	}
}


// -------- Runtime errors ------

void runtime_error(Environment *e, const char *fmt, ...){
	va_list args;
	va_start(args,fmt);
	fprintf(stderr, "Error: ");
	vfprintf(stderr, fmt, args);
	fprintf(stderr, "\n");
	va_end(args);
	e->run_stats->runtime_errors++;
}

void runtime_warning(const char *fmt, ...){
	va_list args;
	va_start(args, fmt);
	fprintf(stderr, "Warning: ");
	vfprintf(stderr, fmt, args);
	fprintf(stderr, "\n");
	va_end(args);
}

void initialize_native_fns(Environment *e);
void env_init(Environment *e, Arena *pa){
  e->persistent    = pa;
	e->vars          = arena_alloc(pa, ENV_INITIAL_VARS * sizeof(Variable));
  e->vars_capacity = ENV_INITIAL_VARS;
  e->scope_start   = 0;
	e->num_vars      = 0;
	e->parent        = NULL;
}


Environment env_create(Arena *pa, Arena *fa, RunStats *run_stats, char *exe_path){
	Environment e;
	env_init(&e, pa);
  e.frame     = fa;
	e.run_stats = run_stats;
	e.exe_path  = exe_path;
  initialize_native_fns(&e);
	return e;
}

Environment * env_root(Environment *e){
  while(e->parent) e = e->parent;
  return e;
}

Arena *env_storage(Environment *e) {
  return e->parent ? e->frame : e->persistent;
}

// Searches newest first, so a let in a block shadows an outer variable
// of the same name until the block ends
int env_variable_idx(Environment *e, const char *name){
	for(int i = (int)e->num_vars - 1; i >= 0; i--){
		if(strcmp(name, e->vars[i].name) == 0) return i;
	}
	return -1;
}


Variable *env_get_variable_from_idx(Environment *e, int idx){
	if(idx < 0) return NULL;
	if((size_t)idx >= e->num_vars) return NULL;
	return &e->vars[idx];
}

Variable *env_find_local(Environment *e, const char *name){
	if(e == NULL) return NULL;
	int i = env_variable_idx(e, name);
	if(i >= 0) return env_get_variable_from_idx(e, i);
	return NULL;

}
Variable *env_find_variable(Environment *e, const char *name){
	if(e == NULL) return NULL;

	for(
			Environment *env  = e;
			env              != NULL;
			env               = env->parent
	){
		int i = env_variable_idx( env, name);
		if(i >= 0) return env_get_variable_from_idx(env, i);
	}

	return NULL;

}

int env_reserve_vars(Environment *e, size_t needed){
  if(needed <= e->vars_capacity) return 1;
  size_t new_capacity = e->vars_capacity * 2;
  while(new_capacity < needed) new_capacity *= 2;

  Variable *new_vars = arena_alloc(env_storage(e), new_capacity * sizeof(Variable));
  if(new_vars == NULL) return 0;

  memcpy(new_vars, e->vars, e->num_vars * sizeof(Variable));
  e->vars          = new_vars;
  e->vars_capacity = new_capacity;
  return 1;
}



void env_alloc_variable(Environment *e, const char *name, Value *value){
  if(!env_reserve_vars(e, e->num_vars + 1)){
    runtime_error(e, "Out of memory allocating variable %s", name);
    return; 
  }
  Arena *storage  = env_storage(e);

	Variable *var   = &e->vars[e->num_vars];
	size_t name_len = strlen(name);

  var->name       = arena_alloc(storage, name_len + 1);
	strcpy(var->name, name);

  var->value      = arena_alloc(storage, sizeof(Value));
	*var->value     = *value;

	e->num_vars++;

	// TODO: Implement reallocation
}

void env_declare_variable(Environment *e, const char *name, Value *value){
  int idx = env_variable_idx(e, name);
  if(idx >= 0 && (size_t)idx >= e->scope_start){ // Same scope: rebind
    *e->vars[idx].value = *value;
  }else{ env_alloc_variable(e, name, value); }
}

void env_set_variable(Environment *e, const char *name, Value *value){
	int idx =  env_variable_idx(e, name);
	if(idx < 0){
		env_alloc_variable(e, name, value);
		return;
	}

	Variable *var = &e->vars[idx];
	*var->value   = *value;
}

void  env_list_variables(Environment  *e){
	for(size_t i = 0; i < e->num_vars; i++){
		printf("%s\n", e->vars[i].name);
	}
}


//============================== 
//
//    Interpreting
//
//============================== 


Value make_num(double num){
	Value v = {
		.valueType    = VALUE_NUMBER,
		.value.number = num
	};
	return v;
}
Value make_complex(double complex num){
	Value v = {
		.valueType            = VALUE_COMPLEX,
		.value.complex_number = num
	};
	return v;
}

Value make_tensor(Tensor tens){
	Value t = {
		.valueType    = VALUE_TENSOR,
		.value.tensor = tens
	};
	return t;
}

Value make_function(Function fun){
	Value v = {
		.valueType = VALUE_FUNCTION,
		.value.fun = fun
	};
	return v;
}

Value value_clone(Arena *a, Value *v);


Tensor clone_tensor(Arena *a, Tensor *old){
  Tensor t = {0};
	if(tensor_init_like(a, &t, old, old->dtype) != 0){
		t.data.re = NULL;
		t.data.cx = NULL;
		t.count   = 0;
		t.ndim    = 0;
		return t;
	}
	if(old->dtype == DTYPE_REAL){
		memcpy(t.data.re, old->data.re, old->count * sizeof(double));
	}else{
		memcpy(t.data.cx, old->data.cx, old->count * sizeof(double complex));
	}
  return t;
}


Tuple clone_tuple(Arena *a, Tuple *src){
  Tuple dst;

  dst.size  = src->size;
  dst.items = arena_alloc(a, src->size * sizeof(Value));

  for(size_t i = 0; i < src->size; i++){
    dst.items[i] = value_clone(a, &src->items[i]);
  }
  return dst;
}

Polynomial clone_poly(Arena *a, Polynomial *p){
  Polynomial poly;
  poly.num_coeffs = p->num_coeffs;
  poly.deg        = p->deg;
  poly.coeffs     = arena_alloc(a, poly.num_coeffs * sizeof(double));
  memcpy(poly.coeffs, p->coeffs, poly.num_coeffs * sizeof(double));
  return poly;
}

TransferFunction clone_tf(Arena *a, TransferFunction *tf){
	Polynomial num = clone_poly(a, &tf->num);
	Polynomial den = clone_poly(a, &tf->den);
	TransferFunction tf_new = {
		.num = num,
		.den = den,
		.Ts  = tf->Ts
	};
  return tf_new;
}

char *clone_string(Arena *a, char *old){
  size_t len = strlen(old);
  char *new = arena_alloc(a, len + 1);
  strcpy(new, old);
  return new;
}

Value value_clone(Arena *a, Value *v){
  Value copy = *v;
  switch(v->valueType){
    case VALUE_COMPLEX: 
      {
        copy.value.complex_number = v->value.complex_number;
        break;
      }
    case VALUE_NUMBER: 
      {
        copy.value.number = v->value.number;
        break;
      }
    case VALUE_BOOLEAN: 
      {
        copy.value.boolean = v->value.boolean;
        break;
      }
    case VALUE_ID: 
      {
        copy.value.id = clone_string(a, v->value.id);
        break;
      }
    case VALUE_STRING: 
      {
        copy.value.str = clone_string(a, v->value.str);
        break;
      }
    case VALUE_TENSOR: 
      {
        copy.value.tensor = clone_tensor(a, &v->value.tensor);
        break;
      }
    case VALUE_TUPLE: 
      {
        copy.value.tuple = clone_tuple(a, &v->value.tuple);
        break;
      }
    case VALUE_POLYNOMIAL: 
      {
        copy.value.poly = clone_poly(a, &v->value.poly);
        break;
      }
    case VALUE_TRANSFER_FUNCTION: 
      {
				copy.value.tf = clone_tf(a, &v->value.tf);
        break;
      }
    default: break;
  }
  return copy;
}

Polynomial poly_new(Arena *a, double *src_coeffs, size_t num_coeffs){
	size_t deg = num_coeffs - 1;
	double *coeffs = arena_alloc(a, num_coeffs * sizeof(double));
  memcpy(coeffs, src_coeffs, num_coeffs * sizeof(double));
	Polynomial p = {
		.coeffs     = coeffs,
		.deg        = deg,
		.num_coeffs = num_coeffs
	};
	return p;
}

Value make_poly(Polynomial poly){
	Value v = {
		.valueType  = VALUE_POLYNOMIAL,
		.value.poly = poly
	};
	return v;
}

Value make_tuple(Tuple tuple){
	Value v = {
		.valueType   = VALUE_TUPLE,
		.value.tuple = tuple
	};
	return v;
}


Value make_transfer_function(TransferFunction tf){
	Value v = {
		.valueType = VALUE_TRANSFER_FUNCTION,
		.value.tf  = tf
	};
	return v;
}

Value make_string(char *str){
	Value v = {
		.valueType = VALUE_STRING,
		.value.str = str
	};
	return v;
}

Value make_boolean(bool value){
	Value v = {
		.valueType     = VALUE_BOOLEAN,
		.value.boolean = value
	};
	return v;
}



Value make_nan(){
	Value v = {
		.valueType    = VALUE_NAN,
		.value.number = 0
	};
	return v;
}

//============================
//
//   Transformations
//
//============================

Polynomial poly_from_num(Arena *a, double n){
	Polynomial poly = alloc_poly(a, 0);
	poly.coeffs[0] = n;
	return poly;
}

Tensor scale_tensor(Arena *a, Tensor *t, double x){
	Tensor tens_new = clone_tensor(a, t);
	if(tens_new.dtype == DTYPE_REAL){
		for(size_t i = 0; i < tens_new.count; i++) tens_new.data.re[i] *= x;
	}else{
		for(size_t i = 0; i < tens_new.count; i++) tens_new.data.cx[i] *= x;
	}
	return tens_new;
}

Polynomial scale_poly(Arena *a, Polynomial *p, double x){
	Polynomial poly = alloc_poly(a, p->deg);
	for(size_t i = 0; i < poly.num_coeffs; i++){
		poly.coeffs[i] = p->coeffs[i] * x;
	}
	return poly;
}


TransferFunction tf_invert(Arena *a, TransferFunction *tf){
	TransferFunction tf_new = {
		.num = clone_poly(a, &tf->den),
		.den = clone_poly(a, &tf->num),
		.Ts  = tf->Ts
	};
	return tf_new;
}

TransferFunction scale_tf(Arena *a, TransferFunction *tf, double x){
	TransferFunction new_tf = clone_tf(a, tf);
	new_tf.num = scale_poly(a, &new_tf.num, x);
	return new_tf;
}

TransferFunction tf_from_poly(Arena *a, Polynomial *p){
	Polynomial num = alloc_poly(a, p->deg);
	memcpy(num.coeffs, p->coeffs, p->num_coeffs * sizeof(double));
	Polynomial den = alloc_poly(a, 0);
	den.coeffs[0] = 1;
	TransferFunction tf = {
		.num = num,
		.den = den,
	};
	return tf;
}

TransferFunction tf_from_num(Arena *a, double n){
	Polynomial num_poly = poly_from_num(a, n);
	return tf_from_poly(a, &num_poly);
}

char *cat_strings(Arena *a, char *str1, char *str2){
  size_t len1    = strlen(str1);
  size_t len2    = strlen(str2);
  size_t new_len = len1 + len2;
  char *new_str  = alloc_string(a, new_len);

  for(size_t i = 0; i < len1; i++){
    new_str[i] = str1[i];
  }
  for(size_t i = len1; i < new_len; i++){
    new_str[i] = str2[i - len1];
  }
  new_str[new_len] = '\0';

  return new_str;
}

static void write_value(Out *out, Arena *ta, Environment *e, Value *value, int indent, bool quote_strings);

static char *string_from_value(Arena *a, Environment *e, Value *v){
	Out out = {.a = a };
	write_value(&out, a, e, v, 0, false);
	return out.buf ? out.buf : cstr_clone(a, "");
}

Value cat_string_value(Arena *a, Environment *e, Value *str, Value *v){
	return make_string(cat_strings(a, str->value.str, string_from_value(a, e, v)));
}
Value cat_value_string(Arena *a, Environment *e, Value *v, Value *str){
	return make_string(cat_strings(a, string_from_value(a, e, v), str->value.str));
}

char *string_from_num(Arena *a, double num){
  char *num_str = arena_alloc(a, 32);
  format_number(num_str, 32, num, DISPLAY_SIG);
  return num_str;
}

//============================
//
//   Algorithms
//
//============================

int modulo(int a, int b){
	int r = a % b;
	return r < 0 ? r + b : r;
}

int poly_is_zero(Polynomial *p){
  for(size_t i = 0; i < p->num_coeffs; i++) if(p->coeffs[i] != 0) return 0;
  return 1;
}


double cancel_add(double a, double b){
	double s = a + b;
	if(fabs(s) <= POLY_CANCEL_TOL * (fabs(a) + fabs(b))) return 0.0;
	return s;
}

void poly_update_degree(Polynomial *p){
  int i = p->num_coeffs - 1;
  while(p->coeffs[i] == 0.0 && i > 0){
		i--;
	}
  p->num_coeffs = i + 1;
  p->deg        = i;
}

Polynomial poly_monic(Arena *a, Polynomial p){
  return scale_poly(a, &p, 1.0/p.coeffs[p.num_coeffs - 1]);
}

int poly_divmod(Arena *arena, Polynomial a, Polynomial b, Polynomial *q_out, Polynomial *r_out){
	poly_update_degree(&a);
	poly_update_degree(&b);

	if(poly_is_zero(&b)){
		return 1;
	}

	if(a.deg < b.deg || poly_is_zero(&a)){
		if(q_out) *q_out = poly_from_num(arena, 0.0);
		if(r_out) *r_out = clone_poly(arena, &a);
		return 0;
	}

	Polynomial q      = alloc_poly(arena, a.deg - b.deg);
	Polynomial r      = clone_poly(arena, &a);
	double lead_coeff = b.coeffs[b.num_coeffs - 1];

	while(r.deg >= b.deg && !poly_is_zero(&r)){
		size_t q_deg    = r.deg - b.deg;
		double coef     = r.coeffs[r.deg] / lead_coeff;
		q.coeffs[q_deg] = coef;

		for(size_t j = 0; j < b.num_coeffs; j++){
			r.coeffs[j + q_deg] = cancel_add(r.coeffs[j + q_deg], -coef * b.coeffs[j]);
		}

		// To avoid floating point issues in the subtraction:
		r.coeffs[r.deg] = 0.0;
		poly_update_degree(&r);
	}

	if(q_out) *q_out = q;
	if(r_out) *r_out = r;

	return 0;
}

double complex  poly_horner_cx(Polynomial p, double complex x){

  // P(x) = a0 + a1*x + a2*x^2 + ... + an*x^n
  // P(x) = a0 + x * (a1 + x * (a2 + x * (a3) ))

  if(p.deg == 0) return p.coeffs[0];

  double complex val = p.coeffs[p.deg];
  for (int i = (int)p.deg - 1; i >= 0; i--) {
    val = val * x + p.coeffs[i];
  }

  return val;

}

double poly_horner(Polynomial p, double x){
	return creal(poly_horner_cx(p, x));
}


void poly_horner_with_derivative(
    Polynomial p,
    double complex x,
    double complex *val_out,
    double complex *der_out
    )
{

  // P(x)  = a0 + a1*x + a2*x^2 + ... + an*x^n
  // P(x)  = a0 + x * (a1 + x * (a2 + x * (a3) ))
  // P'(x) = a1 + 2a2*x + 3a3*x^2 + 4a4x^3 + ... + n * an*x^n - 1
  // P'(x) = a1 + x * (2a2 + x * (3a3 + x * (4a4)))

  if(p.deg == 0) { 
    if(val_out) *val_out = p.coeffs[0];
    if(der_out) *der_out = 0;
    return;
  }

  double complex val = p.coeffs[p.deg];
  double complex der = 0.0;

  for (int i = (int)p.deg - 1; i >= 0; i--) {
    der = der * x + val;
    val = val * x + p.coeffs[i];
  }

  if(val_out) *val_out = val;
  if(der_out) *der_out = der;

}


void poly_aberth_solve(Arena *ta, Polynomial poly, double complex *roots) {
    double *coeffs = poly.coeffs;
    size_t deg = poly.deg;

    if (deg == 0 || coeffs == NULL || roots == NULL ||
        coeffs[deg] == 0.0) {
        return;
    }

    // Cauchy radius
    double radius = 0.0;

    for (size_t i = 0; i < deg; i++) {
        double ratio = fabs(coeffs[i] / coeffs[deg]);
        if (ratio > radius) radius = ratio;
    }

    // Initial estimates on a circle
    double M = radius + 1.0;
    double pi = acos(-1.0);
		double offset = 0.1;

    for (size_t i = 0; i < deg; i++) {
        double theta = 2.0 * pi * i / deg + offset;
        roots[i] = M * cexp(I * theta);
    }

    // Scratch memory
    ArenaMark scratch = arena_save(ta);
    double complex *temp = arena_alloc(
        ta, deg * sizeof(double complex)
    );

    // Aberth-Ehrlich iterations
    bool converged = false;

		int iter = 0;
    for (iter = 0; iter < ABERTH_MAX_ITER; iter++) {
        double max_step = 0.0;

        for (size_t i = 0; i < deg; i++) {
            double complex zi = roots[i];
            double complex pz, der;
            double complex sum = 0.0;

            poly_horner_with_derivative(poly, zi, &pz, &der);

            if (pz == 0.0) {
                temp[i] = 0.0;
                continue;
            }

            // Aberth correction
            for (size_t j = 0; j < deg; j++) {
                if (i == j) continue;

                double complex diff = zi - roots[j];

                if (diff == 0.0) {
                    goto cleanup;
                }

                sum += 1.0 / diff;
            }

            double complex denom = der - pz * sum;

            if (denom == 0.0) {
                goto cleanup;
            }

            double complex delta = pz / denom;

            if (!isfinite(creal(delta)) ||
                !isfinite(cimag(delta))) {
                goto cleanup;
            }

            temp[i] = -delta;

            double step = cabs(delta) / (1.0 + cabs(zi));
            if (step > max_step) max_step = step;
        }

        // Simultaneous update
        for (size_t i = 0; i < deg; i++) {
            roots[i] += temp[i];
        }

        // Convergence
        if (max_step < ABERTH_TOL) {
            converged = true;
            break;
        }
    }

cleanup:
		if (!converged) {
			runtime_warning("Aberth solver did not converge (degree %zu, %d iterations)", deg, iter);
		}

    arena_restore(ta, scratch);
}


Polynomial poly_scaled_to_one(Arena *arena, Polynomial *p){
	double max = 0.0;
	for(size_t i = 0; i < p->num_coeffs; i++) max = MAX(max, fabs(p->coeffs[i]));
	if(max == 0.0) return clone_poly(arena, p);
	return scale_poly(arena, p, 1.0 / max);
}


double poly_max_abs(const Polynomial *p){
	double m = 0;
	for(size_t i = 0; i < p->num_coeffs; i++) m = fmax(m, fabs(p->coeffs[i]));
	return m;
}

Polynomial poly_gcd(Arena *arena, Polynomial a, Polynomial b){
	// Euclid'a gcd algorithm for polynomials
	a = poly_scaled_to_one(arena, &a);
	b = poly_scaled_to_one(arena, &b);
	poly_update_degree(&a);
	poly_update_degree(&b);
	Polynomial q;
	Polynomial r;
	double scale = MAX(poly_max_abs(&a), poly_max_abs(&b));   // 1 after the scaling above
	while (!poly_is_zero(&b)) {
		poly_divmod(arena, a, b, &q, &r);
		a = b;
		if(poly_max_abs(&r) <= GCD_TOL * scale) break;
		b = r;
	}
	return poly_monic(arena, a);
}

TransferFunction tf_simplify(Arena *a, TransferFunction *tf){
	Polynomial g = poly_gcd(a, tf->num, tf->den);

	Polynomial reduced_num = tf->num;
	Polynomial reduced_den = tf->den;
	poly_divmod(a, tf->num, g, &reduced_num, NULL);
	poly_divmod(a, tf->den, g, &reduced_den, NULL);

	TransferFunction new_tf = {
		.num = clone_poly(a, &reduced_num),
		.den = clone_poly(a, &reduced_den),
		.Ts  = tf->Ts
	};

	return new_tf;
}

TransferFunction tf_normalize(Arena *a, TransferFunction *tf){
	double lead = tf->den.coeffs[tf->den.num_coeffs - 1];

	TransferFunction new_tf = {
		.num = scale_poly(a, &tf->num, 1.0 / lead),
		.den = scale_poly(a, &tf->den, 1.0 / lead),
		.Ts  = tf->Ts
	};

	return new_tf;
}


double complex *tf_poles(Arena *ta, TransferFunction tf){
	Polynomial den = tf.den;
	double complex *roots = arena_alloc(ta, den.deg * sizeof(double complex));
	poly_aberth_solve(ta, den, roots);
	return roots;
}

//============================== 
//
//    ODE
//
//============================== 

typedef void (*ODEFn)(double t, double *x, double *dxdt, size_t n, void* data);

void rk4_step(ODEFn f, double t, double *y, double h, size_t n, double *work, void *data){
	double *k   = work;
	double *tmp = work + n;
	double *acc = work + 2*n;

	f(t, y, k, n, data);                                  // k1
	for(size_t i = 0; i < n; i++){ acc[i] = k[i];      tmp[i] = y[i] + h/2*k[i]; }
	f(t + h/2, tmp, k, n, data);                          // k2
	for(size_t i = 0; i < n; i++){ acc[i] += 2*k[i];   tmp[i] = y[i] + h/2*k[i]; }
	f(t + h/2, tmp, k, n, data);                          // k3
	for(size_t i = 0; i < n; i++){ acc[i] += 2*k[i];   tmp[i] = y[i] + h*k[i]; }
	f(t + h, tmp, k, n, data);                            // k4
	for(size_t i = 0; i < n; i++){ y[i] += h/6 * (acc[i] + k[i]); }
}

// x' = Ax + Bu
// y  = Cx + Du
// For a SISO system, which is what is
// currently supported, u is simply a
// number and B = [0,0,...,1]T
// Likewise, C is a row vector and D is 
// also a number.

typedef struct {
	size_t n;
	double *a; // Denominator coefficients [a0,...,an-1]. Assumes that it is normalized.
	double *c; 
	double d;
	double h;  // Integrator step
} LtiSystem;

// h = 0.05 / fastest pole magnitude. 0.5 already keeps RK4 stable, but
// gives errors around 1e-4; 0.05 brings them down to around 1e-8.
double lti_step_size(Arena *a, TransferFunction monic){
	size_t n = monic.den.deg;
	double fastest = 0;
	SCRATCH_SCOPE(a){
		double complex *p = tf_poles(a, monic);
		for(size_t i = 0; i < n; i++) if(cabs(p[i]) > fastest) fastest = cabs(p[i]);
	}       
	return fastest > 0 ? 0.05 / fastest : 0.01;
}

int lti_from_tf(Arena *a, Environment *e, TransferFunction tf, LtiSystem *sys){
	if(tf.num.deg > tf.den.deg){
		runtime_error(e, "Transfer function is improper");
		return 0;
	}
	TransferFunction m = tf_normalize(a, &tf);
	size_t n = m.den.deg;

	sys->n = n;
	sys->a = m.den.coeffs;
	sys->d = n <= m.num.deg ? m.num.coeffs[n] : 0;
	sys->c = arena_alloc(a, n * sizeof(double));

	if(!sys->c) return 0; // Allocation failure

	for(size_t i = 0; i < n; i++){
		double b  = i <= m.num.deg ? m.num.coeffs[i] : 0;
		sys->c[i] = b - sys->a[i] * sys->d;
	}
	sys->h = lti_step_size(a, m);
	return 1;
}

double lti_output(const LtiSystem *sys, const double *x, double u){
	double y = sys->d * u;
	for(size_t i = 0; i < sys->n; i++) y += sys->c[i] * x[i];
	return y;
}

typedef struct {
	const double *a; // normalized den coeffs a[0..n-1] (a[n] == 1 is implied)
	double        u;  
} LtiCtx;
          
void lti_derivative(double t, double *x, double *dxdt, size_t n, void *data){
	// Last row of the companion matrix (a[n] == 1, see LtiCtx)

	LtiCtx *c = data;
	double last = c->u;
	for(size_t i = 0; i < n; i++) last -= c->a[i] * x[i];
	for(size_t i = 0; i + 1 < n; i++) dxdt[i] = x[i + 1];
	dxdt[n - 1] = last;
}     

int lti_simulate(Arena *a, const LtiSystem *sys, double *x, double u,
		const double *ts, size_t m, double *y){
	double *work = arena_alloc(a, (3 * sys->n) * sizeof(double));
	if(!work) return 0;
	LtiCtx ctx = { .a = sys->a, .u = u };

	if(m == 0) return 1;
	// The input starts at t = 0, and the system is at rest before that.
	// Integrating from 0 (not from ts[0]) keeps y(t) independent of which times are requested
	double t = 0;
	for(size_t k = 0; k < m; k++){
		if(ts[k] < 0){
			y[k] = 0;
			continue;
		}
		double span = ts[k] - t;
		if(sys->n > 0 && span > 0){
			size_t steps = (size_t)ceil(span / sys->h);
			double h = span / steps;
			for(size_t s = 0; s < steps; s++)
				rk4_step(lti_derivative, t + s * h, x, h, sys->n, work, &ctx);
		}
		t = ts[k];
		y[k] = lti_output(sys, x, u);
	}
	return 1;
}

double *step_response(Arena *a, Environment *e, TransferFunction tf, const double *ts, size_t m){
	LtiSystem sys;          
	if(!lti_from_tf(a, e, tf, &sys)) return NULL;

	double *x = arena_alloc(a, sys.n * sizeof(double));   // at rest
	double *y = arena_alloc(a, m * sizeof(double));
	if(!x || !y) return NULL;

	if(!lti_simulate(a, &sys, x, 1.0, ts, m, y)) return NULL;
	return y; 
}       

double *impulse_response(Arena *a, Environment *e, TransferFunction tf, const double *ts, size_t
		m){
	LtiSystem sys;
	if(!lti_from_tf(a, e, tf, &sys)) return NULL;
	if(sys.d != 0){
		runtime_error(e, "impulse: system is not strictly proper");
		return NULL;
	}

	double *x = arena_alloc(a, sys.n * sizeof(double));
	double *y = arena_alloc(a, m * sizeof(double));
	if(!x || !y) return NULL;
	x[sys.n - 1] = 1;                    // the impulse kicks the state by B

	if(!lti_simulate(a, &sys, x, 0.0, ts, m, y)) return NULL;
	return y;
}

// ----------------- DT systems -----------------------

double *dt_response(Arena *a, Environment *e, TransferFunction tf, const double *u, size_t
		N){
	// Assume our transfer function is of the form:
	//
	//         B0 + B1*z + B2*z^2 + ... + Bn*z^n
	// TF =   ------------------------------------
	//         A0 + A1*z + A2*z^2 + ... + An*z^n
	//
	// Normalizing for the An term:
	//
	//         b0 + b1*z + b2*z^2 + ... + bn*z^n
	// TF =   ------------------------------------
	//         a0 + a1*z + a2*z^2 + ... + 1*z^n
	//
	// Dividing the numerator and the denominator by z^n
	//
	//         b0*z^(-n) + b1*z^(-n + 1) + ... + bn
	// TF =   ------------------------------------
	//         a0*z^(-n) + a1*z^(-n + 1) + ... + 1
	//
	// Converting it to a FD equation:
	//
	// b0*u[k - n] + b1*u[k - n + 1] + ... + bn*u[k]
	//                    =
	// a0*y[k - n] + a1*y[k - n + 1] + ... + y[k]
	//
	// Or, isolating y[k]:
	//
	// y[k] = b0 * u[k - n] + ... + bn-1*u[k - 1] + bn*u[k]
	//      -(a0 * y[k - n] + ... + an-1*y[k - 1]          )

	TransferFunction norm = tf_normalize(a, &tf);
	size_t deg            = norm.den.deg;

	// y[k] would need u[k + 1], an input from the future
	if(norm.num.deg > deg){
		runtime_error(e, "discrete system is not causal (numerator degree %zu > denominator degree %zu)",
				norm.num.deg, deg);
		return NULL;
	}

	double *y = arena_alloc(a, N * sizeof(double));
	if(!y) return NULL;

	// Starts at k = 0: a biproper system responds to u[0] right away
	for(size_t k = 0; k < N; k++){
		double acc = 0;
		for(size_t i = 0; i <= deg && i <= k; i++){
			size_t c = deg - i;   // Coefficient for delay i
			if(c < norm.num.num_coeffs) acc += norm.num.coeffs[c] * u[k - i]; // Missing = padded with 0
			if(i > 0)                   acc -= norm.den.coeffs[c] * y[k - i];
		}
		y[k] = acc;
	}

	return y;
}

// Sample index for time t. The small nudge keeps 0.3 / 0.1 = 2.9999.. at 3
static size_t dt_sample_index(double t, double Ts){
	return (size_t)floor(t / Ts + 1e-9);
}

// Impulse or step response of a DT system, read at the requested times.
double *dt_response_at(Arena *a, Environment *e, TransferFunction tf, const double *ts, size_t n, bool is_step){
	double *out = arena_alloc(a, n * sizeof(double));
	if(!out) return NULL;
	if(n == 0) return out;

	// Before t = 0 the system is at rest, so out stays 0 there
	if(ts[n - 1] < 0) return out;

	size_t Ns = dt_sample_index(ts[n - 1], tf.Ts) + 1;
	double *u = arena_alloc(a, Ns * sizeof(double));
	if(!u) return NULL;
	u[0] = 1.0;
	if(is_step) for(size_t k = 1; k < Ns; k++) u[k] = 1.0;

	double *y = dt_response(a, e, tf, u, Ns);
	if(!y) return NULL;

	for(size_t j = 0; j < n; j++){
		if(ts[j] >= 0) out[j] = y[dt_sample_index(ts[j], tf.Ts)];
	}
	return out;
}

//============================
//
//   Helpers
//
//============================


const char *fn_name(Value *fn);

bool get_opt_string(Environment *e, const char *fn, size_t argc, Value *argv,
                  size_t i, const char *name, const char *def, const char **out){
	if(i >= argc) { *out = def; return true; }
	if(argv[i].valueType != VALUE_STRING){
		runtime_error(e, "%s: %s must be a string", fn, name);
		return false;
	}
	*out = argv[i].value.str;
	return true;
}

bool get_opt_number(Environment *e, const char *fn, size_t argc, Value *argv,
                  size_t i, const char *name, double def, double *out){
	if(i >= argc) { *out = def; return true; }
	if(argv[i].valueType != VALUE_NUMBER){
		runtime_error(e, "%s: %s must be a number", fn, name);
		return false;
	}
	*out = argv[i].value.number;
	return true;
}

bool get_opt_choice(Environment *e, const char *fn, size_t argc, Value *argv,
                  size_t i, const char *name, const char *const *choices, size_t def_idx,
									size_t *out){
	const char *given;
	if(!get_opt_string(e, fn, argc, argv, i, name, NULL, &given)) return false;
	if(given == NULL) { *out = def_idx; return true; } 

	for(size_t k = 0; choices[k] != NULL; k++){
		if(strcmp(given, choices[k]) == 0){ *out = k; return true; }
	}

	// If not found, list the possible choices in the error msg

	char list[256];
	size_t len = 0;
	list[0] = '\0';

	for(size_t k = 0; choices[k] != NULL; k++){
		buf_append(list, sizeof(list), &len, "%s\"%s\"", k ? ", " : "", choices[k]);
	}

	runtime_error(e, "%s: %s must be one of %s (got \"%s\")", fn, name, list, given);
	return false;
}

const Value *kwarg_get(size_t kwargc, const KwArg *kwargs, const char *name){
	for(size_t i = 0; i < kwargc; i++){
		if(strcmp(kwargs[i].name, name) == 0) return &kwargs[i].value;
	}
	return NULL;
}

// Only returns false if there's an error. If the argument isn't there,
// it returns true and doesn't write to out.
bool kwarg_string(Environment *e, const char *fn, size_t kwargc, const KwArg *kwargs,
		const char *name, const char **out){
	const Value *v = kwarg_get(kwargc, kwargs, name);
	if(v == NULL) return true;
	if(v->valueType != VALUE_STRING){
		runtime_error(e, "%s: %s must be a string", fn, name);
		return false;
	}
	*out = v->value.str;
	return true;
}

// Only returns false if there's an error. If the argument isn't there,
// it returns true and doesn't write to out.
bool kwarg_number(Environment *e, const char *fn, size_t kwargc, const KwArg *kwargs,
		const char *name, double *out){
	const Value *v = kwarg_get(kwargc, kwargs, name);
	if(v == NULL) return true;
	if(v->valueType != VALUE_NUMBER){
		runtime_error(e, "%s: %s must be a number", fn, name);
		return false;
	}
	*out = v->value.number;
	return true;
}

bool kwarg_choice(Environment *e, const char *fn, size_t kwargc, const KwArg *kwargs,
                  const char *name, const char *const *choices, size_t def_idx, size_t *out){
  const char *given = NULL;
  if(!kwarg_string(e, fn, kwargc, kwargs, name, &given)) return false;
  if(given == NULL) { *out = def_idx; return true; }

  for(size_t i = 0; choices[i] != NULL; i++ ){
    if(strcmp(given, choices[i]) == 0){
      *out = i;
      return true;
    }
  }
  
  // No matches found. List the possibilities.

	char list[256];
	size_t len = 0;
	list[0] = '\0';

	for(size_t k = 0; choices[k] != NULL; k++){
		buf_append(list, sizeof(list), &len, "%s\"%s\"", k ? ", " : "", choices[k]);
	}

	runtime_error(e, "%s: %s must be one of %s (got \"%s\")", fn, name, list, given);
	return false;
}

//============================
//
//   Unary Operations
//
//============================

typedef Value (*UnaryFn)(Arena *a, Value *arg);

Value unop_with_nan(Arena *a, Value *arg){
	return make_nan();
}

Value unop_num_plus(Arena *a, Value *arg){
	return make_num(arg->value.number);
}
Value unop_complex_plus(Arena *a, Value *arg){
	return make_complex(arg->value.complex_number);
}
Value unop_tens_plus(Arena *a, Value *arg){
	return make_tensor(arg->value.tensor);
}
Value unop_poly_plus(Arena *a, Value *arg){
	return make_poly(arg->value.poly);
}
Value unop_tf_plus(Arena *a, Value *arg){
	return make_transfer_function(arg->value.tf);
}

Value unop_num_minus(Arena *a, Value *arg){
	return make_num(-1.0 * arg->value.number);
}
Value unop_complex_minus(Arena *a, Value *arg){
	return make_complex(-1.0 * arg->value.complex_number);
}
Value unop_tens_minus(Arena *a, Value *arg){
  Tensor tens = scale_tensor(a, &arg->value.tensor, -1.0);
	return make_tensor(tens);
}
Value unop_poly_minus(Arena *a, Value *arg){
	return make_poly(scale_poly(a, &arg->value.poly, -1.0));
}
Value unop_tf_minus(Arena *a, Value *arg){
	return make_transfer_function(scale_tf(a, &arg->value.tf, -1.0));
}

// ----------- Boolean -------------

bool as_boolean(Value *v);

Value unop_not(Arena *a, Value *arg){
	bool bool_val = as_boolean(&arg[0]);
	return make_boolean(!bool_val);
}

static const UnaryFn unop_dispatch[OP_TYPE_LIST_COUNT][VALUE_TYPE_COUNT] = {
	[OP_PLUS] = {
		[VALUE_NUMBER]            = unop_num_plus,
		[VALUE_COMPLEX]           = unop_complex_plus,
		[VALUE_TENSOR]            = unop_tens_plus,
		[VALUE_POLYNOMIAL]        = unop_poly_plus,
    [VALUE_TRANSFER_FUNCTION] = unop_tf_plus,
		[VALUE_NAN]               = unop_with_nan,
    [VALUE_STRING]            = unop_with_nan,
	},

	[OP_MINUS] = {
		[VALUE_NUMBER]            = unop_num_minus,
		[VALUE_COMPLEX]           = unop_complex_minus,
		[VALUE_TENSOR]            = unop_tens_minus,
		[VALUE_POLYNOMIAL]        = unop_poly_minus,
    [VALUE_TRANSFER_FUNCTION] = unop_tf_minus,
		[VALUE_NAN]               = unop_with_nan,
    [VALUE_STRING]            = unop_with_nan,
	},
	
	[OP_NOT] = {
		[VALUE_NUMBER]            = unop_not,
		[VALUE_COMPLEX]           = unop_not,
		[VALUE_BOOLEAN]           = unop_not,
		[VALUE_NAN]               = unop_not,
	}

};

//============================
//
//   Binary Operations
//
//============================


typedef Value (*BinaryFn)(Arena *a, Environment *e, Value *left, Value *right);


Value op_with_nan(Arena *a, Environment *e, Value *left, Value *right){
	return make_nan();
}


double complex as_complex(Value *v){
	return v->valueType == VALUE_COMPLEX ? v->value.complex_number : v->value.number;
}

Value add_scalar_scalar(Arena *a, Environment *e, Value *left, Value *right){
	if(left->valueType == VALUE_NUMBER && right->valueType == VALUE_NUMBER)
		return make_num(left->value.number + right->value.number);
	return make_complex(as_complex(left) + as_complex(right));
}
Value sub_scalar_scalar(Arena *a, Environment *e, Value *left, Value *right){
	if(left->valueType == VALUE_NUMBER && right->valueType == VALUE_NUMBER)
		return make_num(left->value.number - right->value.number);
	return make_complex(as_complex(left) - as_complex(right));
}
Value mul_scalar_scalar(Arena *a, Environment *e, Value *left, Value *right){
	if(left->valueType == VALUE_NUMBER && right->valueType == VALUE_NUMBER)
		return make_num(left->value.number * right->value.number);
	return make_complex(as_complex(left) * as_complex(right));
}
double mod(double a, double b){
  return a - b * floor(a / b);
}
Value mod_scalar_scalar(Arena *arena, Environment *e, Value *left, Value *right){
  // Complex not supported here
  double a = left->value.number;
  double b = right->value.number;
  return make_num(mod(a,b));
}
Value div_scalar_scalar(Arena *a, Environment *e, Value *left, Value *right){
	if(left->valueType == VALUE_NUMBER && right->valueType == VALUE_NUMBER)
		return make_num(left->value.number / right->value.number);
	return make_complex(as_complex(left) / as_complex(right));
}
Value pow_scalar_scalar(Arena *a, Environment *e, Value *left, Value *right){
	if(left->valueType == VALUE_NUMBER && right->valueType == VALUE_NUMBER)
		return make_num(pow(left->value.number , right->value.number));
	return make_complex(cpow(as_complex(left),  as_complex(right)));
}

// Real-specific

Value eq_scalar_scalar(Arena *a, Environment *e, Value *left, Value *right){
	return make_boolean(as_complex(left) == as_complex(right));
}
Value lt_num_num(Arena *a, Environment *e, Value *left, Value *right){
	return make_boolean(left->value.number < right->value.number);
}
Value gt_num_num(Arena *a, Environment *e, Value *left, Value *right){
	return make_boolean(left->value.number > right->value.number);
}
Value leq_num_num(Arena *a, Environment *e, Value *left, Value *right){
	return make_boolean(left->value.number <= right->value.number);
}
Value geq_num_num(Arena *a, Environment *e, Value *left, Value *right){
	return make_boolean(left->value.number >= right->value.number);
}

// ------------- Polynomials --------------------

Value add_num_poly(Arena *a, Environment *e, Value *left, Value *right){
		double num       =  left->valueType == VALUE_NUMBER ? left->value.number : right->value.number;
		Polynomial  poly =  left->valueType == VALUE_POLYNOMIAL ? left->value.poly : right->value.poly;

		Polynomial pnew  =  clone_poly(a, &poly);

		pnew.coeffs[0]   += num;
		return make_poly(pnew);
}

Value add_poly_poly(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial p1    = left->value.poly;
		Polynomial p2    = right->value.poly;
		size_t max_size  = MAX(p1.num_coeffs, p2.num_coeffs);

		Polynomial pnew = alloc_poly(a, max_size - 1);

		for(size_t i = 0; i < max_size; i++){
			double v1 = 0;
			double v2 = 0;
			if(i < p1.num_coeffs) v1 = p1.coeffs[i];
			if(i < p2.num_coeffs) v2 = p2.coeffs[i];
			pnew.coeffs[i] = cancel_add(v1, v2);
		}

		poly_update_degree(&pnew);
		return make_poly(pnew);
}

Value sub_num_poly(Arena *a, Environment *e, Value *left, Value *right){
		double num          = left->value.number;
		Polynomial  poly    = right->value.poly;

    Polynomial new_poly = scale_poly(a, &poly, -1.0);

		new_poly.coeffs[0] = num + new_poly.coeffs[0];
		return make_poly(new_poly);
}

Value sub_poly_num(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial  poly    = left->value.poly;
		double num          = right->value.number;

    Polynomial new_poly = clone_poly(a, &poly);

		new_poly.coeffs[0] -= num;
		return make_poly(new_poly);
}



Value sub_poly_poly(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial p1    = left->value.poly;
		Polynomial p2    = right->value.poly;
		size_t max_size  = MAX(p1.num_coeffs, p2.num_coeffs);

		Polynomial pnew = alloc_poly(a, max_size - 1);

		for(size_t i = 0; i < max_size; i++){
			double v1 = 0;
			double v2 = 0;
			if(i < p1.num_coeffs) v1 = p1.coeffs[i];
			if(i < p2.num_coeffs) v2 = p2.coeffs[i];
			pnew.coeffs[i] = cancel_add(v1, -v2);
		}

		poly_update_degree(&pnew);
		return make_poly(pnew);
}

Value mul_poly_poly(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial p1   = left->value.poly;
		Polynomial p2   = right->value.poly;

    size_t new_deg  = p1.deg + p2.deg;
		Polynomial pnew = alloc_poly(a, new_deg);

		for(size_t i = 0; i < p1.num_coeffs; i++){
      for(size_t j = 0; j < p2.num_coeffs; j++){
        pnew.coeffs[i + j] += p1.coeffs[i] * p2.coeffs[j];
      }
		}
    
		return make_poly(pnew);
}

Value mul_num_poly(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial p = left->valueType == VALUE_POLYNOMIAL ? left->value.poly : right->value.poly;
		double num   = left->valueType == VALUE_NUMBER ? left->value.number : right->value.number;

		Polynomial pnew = scale_poly(a, &p, num);
		return make_poly(pnew);
}


Value div_poly_poly(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial p1 = left->value.poly;
		Polynomial p2 = right->value.poly;

		TransferFunction tf  = {
			.num = clone_poly(a, &p1),
			.den = clone_poly(a, &p2),
			.Ts  = 0
		};
    
		return make_transfer_function(tf_simplify(a, &tf));
}


Value ordered_div_num_poly(Arena *a, Environment *e, Value *left, Value *right){
		double num   = left->value.number;
    Polynomial p = right->value.poly; 

		Polynomial pnew = poly_from_num(a, num);

    TransferFunction tf = {
      .num = pnew,
      .den = p
    };

		return make_transfer_function(tf_simplify(a, &tf));
}

Value ordered_div_poly_num(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial p = left->valueType == VALUE_POLYNOMIAL ? left->value.poly : right->value.poly;
		double num   = left->valueType == VALUE_NUMBER ? left->value.number : right->value.number;

    Value poly_value = make_poly(p);
    Value inv_num    = make_num(1.0/num);

    return mul_num_poly(a, e, &inv_num, &poly_value);
}

static bool integer_exponent(Environment *e, Value *v, long *out){
	if(v->valueType != VALUE_NUMBER){
		runtime_error(e, "^: polynomials can only be raised to integer powers");
		return false;
	}
	double raw = v->value.number;
	if(trunc(raw) != raw){
		runtime_error(e, "^: polynomials can only be raised to integer powers (given %g)", raw);
		return false;
	}
	if(fabs(raw) > POW_MAX_EXP){
		runtime_error(e, "^: exponent %g is too large (at most %d)", raw, POW_MAX_EXP);
		return false;
	}
	*out = (long)raw;
	return true;
}

static Polynomial poly_mul(Arena *a, Polynomial p1, Polynomial p2){
	Polynomial pnew = alloc_poly(a, p1.deg + p2.deg);
	for(size_t i = 0; i < p1.num_coeffs; i++){
		for(size_t j = 0; j < p2.num_coeffs; j++){
			pnew.coeffs[i + j] += p1.coeffs[i] * p2.coeffs[j];
		}
	}
	return pnew;
}

// p^n for n >= 0, by repeated squaring: O(log n) multiplications
static Polynomial poly_pow(Arena *a, Polynomial p, unsigned long n){
	Polynomial result = poly_from_num(a, 1.0);
	Polynomial base   = p;
	while(n > 0){
		if(n & 1) result = poly_mul(a, result, base);
		n >>= 1;
		if(n > 0) base = poly_mul(a, base, base);
	}
	return result;
}

Value pow_poly_scalar(Arena *a, Environment *e, Value *left, Value *right){
	long n;
	if(!integer_exponent(e, right, &n)) return make_nan();

	Polynomial p = left->value.poly;
	if(n >= 0) return make_poly(poly_pow(a, p, (unsigned long)n));

	// Negative powers leave the polynomials: p^-n = 1 / p^n
	if(poly_is_zero(&p)){
		runtime_error(e, "^: zero polynomial raised to a negative power");
		return make_nan();
	}
	TransferFunction tf = {
		.num = poly_from_num(a, 1.0),
		.den = poly_pow(a, p, (unsigned long)(-n)),
		.Ts  = 0
	};
	return make_transfer_function(tf);
}

// (num/den)^n = num^n / den^n. If num and den share no factors, neither do
// their powers, so there's nothing to simplify. Ts is kept, so zvar(Ts)^-1
// stays discrete
Value pow_tf_scalar(Arena *a, Environment *e, Value *left, Value *right){
	long n;
	if(!integer_exponent(e, right, &n)) return make_nan();

	TransferFunction tf = left->value.tf;
	Polynomial top = n >= 0 ? tf.num : tf.den;
	Polynomial bot = n >= 0 ? tf.den : tf.num;
	if(poly_is_zero(&bot)){
		runtime_error(e, "^: zero transfer function raised to a negative power");
		return make_nan();
	}
	unsigned long k = (unsigned long)(n >= 0 ? n : -n);

	TransferFunction out = {
		.num = poly_pow(a, top, k),
		.den = poly_pow(a, bot, k),
		.Ts  = tf.Ts
	};
	return make_transfer_function(out);
}


// ------------- Transfer Functions --------------------

bool as_tf(Arena *a, Value *v, TransferFunction *out){
	if(v->valueType == VALUE_TRANSFER_FUNCTION) {
		*out = v->value.tf; return true;
	}
	if(v->valueType == VALUE_POLYNOMIAL) {
		*out = tf_from_poly(a, &v->value.poly); return true;
	}
	if(v->valueType == VALUE_NUMBER) {
		*out = tf_from_num(a, v->value.number); return true;
	}
	return false;
}

bool tf_same_domain(Environment *e, const char *op, TransferFunction *a, TransferFunction *b){
	if(a->Ts == b->Ts) return true;
	runtime_error(e, "%s: can't combine systems with different sample times (%g and %g)",
			          op,  a->Ts, b->Ts);
	return false;
}

Value add_tf_tf(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf1 = left->value.tf;
    TransferFunction tf2 = right->value.tf;
		if(!tf_same_domain(e, "+", &tf1, &tf2)) return make_nan();

    // A     C
    // -  +  -
    // B     D

    Value A = make_poly(tf1.num);
    Value B = make_poly(tf1.den);
    Value C = make_poly(tf2.num);
    Value D = make_poly(tf2.den);

    Value AD = mul_poly_poly(a, e, &A, &D);
    Value BC = mul_poly_poly(a, e, &B, &C);
    Value BD = mul_poly_poly(a, e, &B, &D);

    Value AD_BC = add_poly_poly(a, e, &AD, &BC);

    TransferFunction tf = {
      .num = AD_BC.value.poly,
      .den = BD.value.poly,
			.Ts  = tf1.Ts	,
    };

    return make_transfer_function(tf_simplify(a, &tf));
}

Value sub_tf_tf(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf1 = left->value.tf;
    TransferFunction tf2 = right->value.tf;
		if(!tf_same_domain(e, "-", &tf1, &tf2)) return make_nan();

    // A     C
    // -  -  -
    // B     D

    Value A = make_poly(tf1.num);
    Value B = make_poly(tf1.den);
    Value C = make_poly(tf2.num);
    Value D = make_poly(tf2.den);

    Value AD = mul_poly_poly(a, e, &A, &D);
    Value BC = mul_poly_poly(a, e, &B, &C);
    Value BD = mul_poly_poly(a, e, &B, &D);

    Value AD_BC = sub_poly_poly(a, e, &AD, &BC);

    TransferFunction tf = {
      .num = AD_BC.value.poly,
      .den = BD.value.poly,
			.Ts  = tf1.Ts,
    };

    return make_transfer_function(tf_simplify(a, &tf));
}

Value mul_tf_tf(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf1 = left->value.tf;
    TransferFunction tf2 = right->value.tf;
		if(!tf_same_domain(e, "*", &tf1, &tf2)) return make_nan();

    // A     C
    // -  *  -
    // B     D

    Value A = make_poly(tf1.num);
    Value B = make_poly(tf1.den);
    Value C = make_poly(tf2.num);
    Value D = make_poly(tf2.den);

    Value AC = mul_poly_poly(a, e, &A, &C);
    Value BD = mul_poly_poly(a, e, &B, &D);

    TransferFunction tf = {
      .num = AC.value.poly,
      .den = BD.value.poly,
			.Ts  = tf1.Ts,
    };

    return make_transfer_function(tf_simplify(a, &tf));
}

Value mul_tf_poly(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf = left->valueType == VALUE_TRANSFER_FUNCTION ? left->value.tf : right->value.tf;
    Polynomial poly     = left->valueType == VALUE_TRANSFER_FUNCTION ? right->value.poly : left->value.poly;

		TransferFunction poly_tf = tf_from_poly(a, &poly);
		poly_tf.Ts               = tf.Ts;
		Value tf_val             = make_transfer_function(tf);
		Value poly_tf_val        = make_transfer_function(poly_tf);

    return mul_tf_tf(a, e, &tf_val, &poly_tf_val);
}

Value add_tf_poly(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf = left->valueType == VALUE_TRANSFER_FUNCTION ? left->value.tf : right->value.tf;
    Polynomial poly     = left->valueType == VALUE_TRANSFER_FUNCTION ? right->value.poly : left->value.poly;

		TransferFunction poly_tf = tf_from_poly(a, &poly);
		poly_tf.Ts               = tf.Ts;
		Value tf_val             = make_transfer_function(tf);
		Value poly_tf_val        = make_transfer_function(poly_tf);

    return add_tf_tf(a, e, &tf_val, &poly_tf_val);
}

Value sub_tf_poly(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf = left->value.tf;
    Polynomial poly     = right->value.poly;

		TransferFunction poly_tf = tf_from_poly(a, &poly);
		poly_tf.Ts               = tf.Ts;
		Value tf_val             = make_transfer_function(tf);
		Value poly_tf_val        = make_transfer_function(poly_tf);

    return sub_tf_tf(a, e, &tf_val, &poly_tf_val);
}

Value sub_poly_tf(Arena *a, Environment *e, Value *left, Value *right){
    Polynomial poly     = left->value.poly;
    TransferFunction tf = right->value.tf;

		TransferFunction poly_tf = tf_from_poly(a, &poly);
		poly_tf.Ts               = tf.Ts;
		Value tf_val             = make_transfer_function(tf);
		Value poly_tf_val        = make_transfer_function(poly_tf);

    return sub_tf_tf(a, e, &poly_tf_val, &tf_val);
}

Value add_num_tf(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf = left->valueType == VALUE_TRANSFER_FUNCTION ? left->value.tf : right->value.tf;
    double num          = left->valueType == VALUE_TRANSFER_FUNCTION ? right->value.number : left->value.number;

		TransferFunction num_tf = tf_from_num(a, num);
		num_tf.Ts               = tf.Ts;
		Value tf_val            = make_transfer_function(tf);
		Value num_tf_val        = make_transfer_function(num_tf);

    return add_tf_tf(a, e, &tf_val, &num_tf_val);
}


Value sub_tf_num(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf = left->value.tf;
    double num          = right->value.number;

		TransferFunction num_tf = tf_from_num(a, num);
		num_tf.Ts               = tf.Ts;
		Value tf_val            = make_transfer_function(tf);
		Value num_tf_val        = make_transfer_function(num_tf);

    return sub_tf_tf(a, e, &tf_val, &num_tf_val);
}
Value sub_num_tf(Arena *a, Environment *e, Value *left, Value *right){
    double num          = left->value.number;
    TransferFunction tf = right->value.tf;

		TransferFunction num_tf = tf_from_num(a, num);
		num_tf.Ts               = tf.Ts;
		Value tf_val            = make_transfer_function(tf);
		Value num_tf_val        = make_transfer_function(num_tf);

    return sub_tf_tf(a, e, &num_tf_val, &tf_val);
}
Value mul_num_tf(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf = left->valueType == VALUE_TRANSFER_FUNCTION ? left->value.tf : right->value.tf;
    double num          = left->valueType == VALUE_TRANSFER_FUNCTION ? right->value.number : left->value.number;

		TransferFunction new_tf = scale_tf(a, &tf, num);
    return make_transfer_function(new_tf);
}
Value div_num_tf(Arena *a, Environment *e, Value *left, Value *right){
    double num          = left->value.number;
    TransferFunction tf = right->value.tf;

		TransferFunction inv_tf = tf_invert(a, &tf);
		TransferFunction new_tf = scale_tf(a, &inv_tf, num);

    return make_transfer_function(new_tf);
}

Value div_tf_num(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf = left->value.tf;
    double num          = right->value.number;

		TransferFunction new_tf = scale_tf(a, &tf, 1.0/num);

    return make_transfer_function(new_tf);
}

Value div_tf_tf(Arena *a, Environment *e, Value *left, Value *right){
    TransferFunction tf1 = left->value.tf;
    TransferFunction tf2 = right->value.tf;
		if(!tf_same_domain(e, "/", &tf1, &tf2)) return make_nan();

		TransferFunction inv_tf2 = tf_invert(a, &tf2);

		Value tf1_val     = make_transfer_function(tf1);
		Value inv_tf2_val = make_transfer_function(inv_tf2);

    return mul_tf_tf(a, e, &tf1_val, &inv_tf2_val);
}

Value div_poly_tf(Arena *a, Environment *e, Value *left, Value *right){
		Polynomial p        = left->value.poly;
		TransferFunction tf = right->value.tf;

		TransferFunction tf_inv  = tf_invert(a, &tf);
		TransferFunction tf_poly = tf_from_poly(a, &p);
		tf_poly.Ts               = tf.Ts;
		
		Value tf_inv_val  = make_transfer_function(tf_inv);
		Value tf_poly_val = make_transfer_function(tf_poly);

		return mul_tf_tf(a, e, &tf_inv_val, &tf_poly_val);
}

Value div_tf_poly(Arena *a, Environment *e, Value *left, Value *right){
		TransferFunction tf = left->value.tf;
		Polynomial p        = right->value.poly;

		TransferFunction tf_poly     = tf_from_poly(a, &p);
		tf_poly.Ts                   = tf.Ts;
		TransferFunction tf_poly_inv = tf_invert(a, &tf_poly);

		Value tf_val                 = make_transfer_function(tf);
		Value tf_poly_inv_val        = make_transfer_function(tf_poly_inv);
		return mul_tf_tf(a, e, &tf_val, &tf_poly_inv_val);
		
}

// ----------- Strings ------------------

Value cat_num_str(Arena *a, Environment *e, Value *left, Value *right){
  double num    = left->value.number;
  char *str     = right->value.str;
  char *num_str = string_from_num(a, num);
  return make_string(cat_strings(a, num_str, str));
}

Value cat_str_num(Arena *a, Environment *e, Value *left, Value *right){
  char *str  = left->value.str;
  double num = right->value.number;
  char *num_str = string_from_num(a, num);
  return make_string(cat_strings(a, str, num_str));
}

Value cat_str_str(Arena *a, Environment *e, Value *left, Value *right){
  char *str1 = left->value.str;
  char *str2 = right->value.str;
  return make_string(cat_strings(a, str1, str2));
}
Value eq_str_str(Arena *a, Environment *e, Value *left, Value *right){
		return make_boolean(strcmp(left->value.str, right->value.str) == 0);
}

//------------ Tensors --------------

Value mul_tensor_tensor(Arena *a, Environment *e, Value *left, Value *right){
	Tensor x = left->value.tensor;
	Tensor y = right->value.tensor;

	if(x.sizes[x.ndim - 1] != y.sizes[0]){
		runtime_error(e, "@: inner dimensions don't match (%zu and %zu)",
				x.sizes[x.ndim - 1], y.sizes[0]);
		return make_nan();
	}

	// vector @ vector contracts to 0 dimensions: return a scalar
	if(x.ndim == 1 && y.ndim == 1){
		double complex dot;
		if(tensor_dot(a, &x, &y, &dot) != 0){
			runtime_error(e, "@: could not compute dot product");
			return make_nan();
		}
		if(x.dtype == DTYPE_REAL && y.dtype == DTYPE_REAL) return make_num(creal(dot));
		return make_complex(dot);
	}

	Tensor out;
	if(tensor_contract(a, &x, &y, &out) != 0){
		runtime_error(e, "@: result would have more than %d dimensions, or not enough memory", MAX_DIMS);
		return make_nan();
	}
	return make_tensor(out);
}

Value eq_tensor_tensor(Arena *a, Environment *e, Value *left, Value *right){
	Tensor x = left->value.tensor;
	Tensor y = right->value.tensor;

	if(x.ndim != y.ndim) return make_boolean(false);
	for(size_t k = 0; k < x.ndim; k++){ if(x.sizes[k] != y.sizes[k]) return make_boolean(false); }

	size_t indices[MAX_DIMS];
	for(size_t d = 0; d < x.count; d++){
		tensor_unravel_index(&x, indices, d);
		if(tensor_get_cx(&x, tensor_get_offset(&x, indices)) !=
			 tensor_get_cx(&y, tensor_get_offset(&y, indices))){ return make_boolean(false); }
	}
	
	return make_boolean(true);
}



//------------ Broadcasting --------------

#define BROADCAST_OP(name, sym, re_expr, cx_expr)                                             \
    static double         re_##name(double x, double y) { return (re_expr); }                 \
    static double complex cx_##name(double complex x, double complex y) { return (cx_expr); } \
  Value broadcast_##name(Arena *a, Environment *e, Value *l, Value *r) {                      \
    return broadcast(a, e, sym, l, r, re_##name, cx_##name);                                  \
  }
#define BROADCAST_OP_REAL(name, sym, re_expr)                                 \
    static double         re_##name(double x, double y) { return (re_expr); } \
  Value broadcast_##name(Arena *a, Environment *e, Value *l, Value *r) {      \
    return broadcast(a, e, sym, l, r, re_##name, NULL);                       \
  }

typedef double         (*ScalarOpRe)(double, double);
typedef double complex (*ScalarOpCx)(double complex, double complex);

typedef Tensor Operand;

int as_operand(Value *v, Operand *out){
	*out = (Operand){0};
  switch (v->valueType) {
    case VALUE_NUMBER: 
      {
				out->dtype   = DTYPE_REAL;
				out->data.re = &v->value.number;
				out->ndim    = 0;
				out->count   = 1;
        return 1;
      }
    case VALUE_COMPLEX: 
      {
				out->dtype   = DTYPE_COMPLEX;
				out->data.cx = &v->value.complex_number;
				out->ndim    = 0;
				out->count   = 1;
        return 1;
      }
    case VALUE_TENSOR: 
      {
				*out = v->value.tensor;
        return 1;
      }
    default: return 0;
  }
  return 0;
}

// Broadcasting here follows the Numpy convention
// A:           (4,3,3)
// B:           (3,1)
// stride(A):   (9,3,1)
// stride(B):   (1,1)
// ------ Right-align and pad with ones ----
// A:           (4,3,3)
// B:           (1,3,1)
// ------ Right-align and pad with ones ----
// Out:         (4,3,3)
// ------ Pick strides based on Out ----
// stride(A):   (9,3,1)
// stride(B):   (0,1,0)

int broadcast_kernel(
		size_t xdim,
		size_t ydim,
		size_t *xsizes,
		size_t *ysizes,
		size_t *nd_out,
		size_t *sizes_out
		)
{
	size_t nd = xdim > ydim ? xdim : ydim;
	for(size_t i = 0; i < nd; i++)	{
		size_t xs = i < xdim ? xsizes[xdim - 1 - i] : 1;
		size_t ys = i < ydim ? ysizes[ydim - 1 - i] : 1;
		if(xs != ys && xs != 1 && ys != 1) return 1; // Incompatible
		sizes_out[nd - 1 - i] = (xs == 1) ? ys : xs;
	}
	*nd_out = nd;
	return 0;
}

int broadcast_shape(Operand *x, Operand *y, size_t *nd_out, size_t *sizes_out){
	return broadcast_kernel(x->ndim, y->ndim, x->sizes, y->sizes, nd_out, sizes_out);
}

void broadcast_view(Operand *v, size_t nd, const size_t *sizes){
	size_t pad = nd - v->ndim;
	size_t strides[MAX_DIMS];
	for(size_t d = 0; d < nd; d++){
		if(d < pad){
			strides[d] = 0;
		}else{
			size_t src = d - pad;
			// If the original size was 1, we stretch it (0), else, we stride as usual
			strides[d] = (v->sizes[src] == 1) ? 0 : v->strides[src];
		}
	}
	v->ndim = nd;
	for(size_t d = 0; d < nd; d++){
		v->strides[d] = strides[d];
		v->sizes[d]   = sizes[d];
	}
}


Value broadcast(Arena *a, Environment *e, const char *sym, Value *l, Value *r, ScalarOpRe reop, ScalarOpCx cxop){
  Operand x, y;
  if(!as_operand(l, &x) || !as_operand(r, &y)){
    runtime_error(e, "%s: unsupported operand types", sym);
    return make_nan();
  }
	size_t nd_out;
	size_t sizes_out[MAX_DIMS];
	if(broadcast_shape(&x, &y, &nd_out, sizes_out) != 0){
    runtime_error(e, "%s: incompatible broadcast shapes", sym);
    return make_nan();
	}

	broadcast_view(&x, nd_out, sizes_out);
	broadcast_view(&y, nd_out, sizes_out);

	DType dtype = DTYPE_REAL;
	if(x.dtype == DTYPE_COMPLEX || y.dtype == DTYPE_COMPLEX) dtype = DTYPE_COMPLEX;
  if(dtype == DTYPE_COMPLEX && cxop == NULL){
    runtime_error(e, "%s: not defined for complex numbers", sym);
    return make_nan();
  }

	Tensor out;
	if(tensor_init(a, &out, nd_out, sizes_out, dtype) != 0){
    runtime_error(e, "%s: could not allocate result", sym);
    return make_nan();
	}

	size_t indices[MAX_DIMS];
	for(size_t i = 0; i < out.count; i++){
		tensor_unravel_index(&out, indices, i);
		if(dtype == DTYPE_REAL){
			out.data.re[i] = reop(
				x.data.re[tensor_get_offset(&x, indices)],
				y.data.re[tensor_get_offset(&y, indices)]
			);
		}else{
			out.data.cx[i] = cxop(
				tensor_get_cx(&x, tensor_get_offset(&x, indices)),
				tensor_get_cx(&y, tensor_get_offset(&y, indices))
			);
		}
	}
	
	return make_tensor(out);
}


BROADCAST_OP(add, "+", x + y      ,  x + y)
BROADCAST_OP(sub, "-", x - y      ,  x - y)
BROADCAST_OP(mul, "*", x * y      ,  x * y)
BROADCAST_OP(div, "/", x / y      ,  x / y)
BROADCAST_OP(pow, "^", pow(x,y)   ,  cpow(x, y))
BROADCAST_OP_REAL(mod, "%", mod(x,y))


// --------------- Booleans -------------

bool as_boolean(Value *v){
	if(v->valueType == VALUE_BOOLEAN) return v->value.boolean;
	if(v->valueType == VALUE_NUMBER) return v->value.number;
	if(v->valueType == VALUE_COMPLEX) return v->value.complex_number;
	if(v->valueType == VALUE_NAN) return false;
	return true;
}

Value promote_bool_to_number(const Value *v){
	return make_num(v->value.boolean ? 1 : 0);
}

Value eq_boolean(Arena *a, Environment *e, Value *left, Value *right){
	bool v_left  = as_boolean(left);
	bool v_right = as_boolean(right);
	return make_boolean(v_left == v_right);
}

Value and_boolean(Arena *a, Environment *e, Value *left, Value *right){
	bool v_left  = as_boolean(left);
	bool v_right = as_boolean(right);
	return make_boolean(v_left && v_right);
}

Value or_boolean(Arena *a, Environment *e, Value *left, Value *right){
	bool v_left  = as_boolean(left);
	bool v_right = as_boolean(right);
	return make_boolean(v_left || v_right);
}

bool op_is_arithmetic(OpType op){
	return  op == OP_PLUS  ||
					op == OP_MUL   ||	
					op == OP_DIV   ||	
					op == OP_MINUS ||
					op == OP_POW;
}


static const IrOp binop_to_ir[OP_TYPE_LIST_COUNT] = {
	[OP_PLUS]  = IR_ADD,
	[OP_MINUS] = IR_SUB,
	[OP_MUL]   = IR_MUL,
	[OP_DIV]   = IR_DIV,
	[OP_POW]   = IR_POW,
	[OP_TMUL]  = IR_MATMUL,
};

static const BinaryFn binop_dispatch[OP_TYPE_LIST_COUNT][VALUE_TYPE_COUNT][VALUE_TYPE_COUNT] = {
	[OP_PLUS] = {
		[VALUE_NUMBER]              = {
			[VALUE_NUMBER]            = add_scalar_scalar,
			[VALUE_COMPLEX]           = add_scalar_scalar,
			[VALUE_BOOLEAN]           = add_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_add,
			[VALUE_POLYNOMIAL]        = add_num_poly,
			[VALUE_TRANSFER_FUNCTION] = add_num_tf,
			[VALUE_STRING]            = cat_value_string,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_COMPLEX]              = {
			[VALUE_NUMBER]            = add_scalar_scalar,
			[VALUE_COMPLEX]           = add_scalar_scalar,
			[VALUE_BOOLEAN]           = add_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_add,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_STRING]            = cat_value_string,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TENSOR] = {
			[VALUE_NUMBER]            = broadcast_add,
			[VALUE_COMPLEX]           = broadcast_add,
			[VALUE_BOOLEAN]           = broadcast_add,
			[VALUE_TENSOR]            = broadcast_add,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_STRING]            = cat_value_string,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_POLYNOMIAL] = {
			[VALUE_NUMBER]            = add_num_poly,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = add_poly_poly,
			[VALUE_TRANSFER_FUNCTION] = add_tf_poly,
			[VALUE_STRING]            = cat_value_string,
			[VALUE_NAN]               = op_with_nan,
		},
    [VALUE_TRANSFER_FUNCTION] = {
			[VALUE_NUMBER]            = add_num_tf,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = add_tf_poly,
			[VALUE_TRANSFER_FUNCTION] = add_tf_tf,
			[VALUE_STRING]            = cat_value_string,
			[VALUE_NAN]               = op_with_nan,
    },
		[VALUE_STRING] = {
			[VALUE_NUMBER]            = cat_string_value,
			[VALUE_COMPLEX]           = cat_string_value,
			[VALUE_TENSOR]            = cat_string_value,
			[VALUE_POLYNOMIAL]        = cat_string_value,
			[VALUE_TRANSFER_FUNCTION] = cat_string_value,
			[VALUE_BOOLEAN]           = cat_string_value,
			[VALUE_TUPLE]             = cat_string_value,
			[VALUE_STRING]            = cat_string_value,    
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TUPLE] = {
			[VALUE_STRING]            = cat_value_string,    
		},
		[VALUE_BOOLEAN] = {
			[VALUE_STRING]            = cat_value_string,    
		},
		[VALUE_NAN] = {
			[VALUE_NUMBER]            = op_with_nan,
			[VALUE_COMPLEX]           = op_with_nan,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		} 
	},

	[OP_MINUS] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER]            = sub_scalar_scalar,
			[VALUE_COMPLEX]           = sub_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_sub,
			[VALUE_POLYNOMIAL]        = sub_num_poly,
			[VALUE_TRANSFER_FUNCTION] = sub_num_tf,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_COMPLEX]              = {
			[VALUE_NUMBER]            = sub_scalar_scalar,
			[VALUE_COMPLEX]           = sub_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_sub,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_STRING]            = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TENSOR] = {
			[VALUE_NUMBER]            = broadcast_sub,
			[VALUE_COMPLEX]           = broadcast_sub,
			[VALUE_TENSOR]             = broadcast_sub,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_POLYNOMIAL] = {
			[VALUE_NUMBER]            = sub_poly_num,
			[VALUE_TENSOR]             = op_with_nan,
			[VALUE_POLYNOMIAL]        = sub_poly_poly,
			[VALUE_TRANSFER_FUNCTION] = sub_poly_tf,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TRANSFER_FUNCTION] = {
			[VALUE_NUMBER]            = sub_tf_num,
			[VALUE_TENSOR]             = op_with_nan,
			[VALUE_POLYNOMIAL]        = sub_tf_poly,
			[VALUE_TRANSFER_FUNCTION] = sub_tf_tf,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_NAN] = {
			[VALUE_NUMBER]            = op_with_nan,
			[VALUE_COMPLEX]           = op_with_nan,
			[VALUE_TENSOR]             = op_with_nan,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		} 
	},

	[OP_MUL] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER]            = mul_scalar_scalar,
			[VALUE_COMPLEX]           = mul_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_mul,
			[VALUE_POLYNOMIAL]        = mul_num_poly,
			[VALUE_TRANSFER_FUNCTION] = mul_num_tf,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_COMPLEX] = {
			[VALUE_NUMBER]            = mul_scalar_scalar,
			[VALUE_COMPLEX]           = mul_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_mul,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TENSOR] = {
			[VALUE_NUMBER]            = broadcast_mul,
			[VALUE_COMPLEX]           = broadcast_mul,
			[VALUE_TENSOR]            = broadcast_mul,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_POLYNOMIAL] = {
			[VALUE_NUMBER]            = mul_num_poly,
			[VALUE_TENSOR]             = op_with_nan,
			[VALUE_POLYNOMIAL]        = mul_poly_poly,
			[VALUE_TRANSFER_FUNCTION] = mul_tf_poly,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TRANSFER_FUNCTION] = {
			[VALUE_NUMBER]            = mul_num_tf,
			[VALUE_TENSOR]             = op_with_nan,
			[VALUE_POLYNOMIAL]        = mul_tf_poly,
			[VALUE_TRANSFER_FUNCTION] = mul_tf_tf,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_NAN] = {
			[VALUE_NUMBER]            = op_with_nan,
			[VALUE_COMPLEX]           = op_with_nan,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		} 
	},

	[OP_MOD] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER]            = mod_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_mod,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TENSOR] = {
			[VALUE_NUMBER]            = broadcast_mod,
			[VALUE_TENSOR]            = broadcast_mod,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_NAN] = {
			[VALUE_NUMBER]            = op_with_nan,
			[VALUE_COMPLEX]           = op_with_nan,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		} 
	},

	[OP_DIV] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER]            = div_scalar_scalar,
			[VALUE_COMPLEX]           = div_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_div,
      [VALUE_POLYNOMIAL]        = ordered_div_num_poly,
			[VALUE_TRANSFER_FUNCTION] = div_num_tf,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_COMPLEX] = {
			[VALUE_NUMBER]            = div_scalar_scalar,
			[VALUE_COMPLEX]           = div_scalar_scalar,
			[VALUE_TENSOR]            = broadcast_div,
      [VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_TENSOR] = {
			[VALUE_NUMBER]            = broadcast_div,
			[VALUE_COMPLEX]           = broadcast_div,
			[VALUE_TENSOR]            = broadcast_div,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		},
		[VALUE_POLYNOMIAL] = {
			[VALUE_NUMBER]            = ordered_div_poly_num,
			[VALUE_TENSOR]            = op_with_nan,
      [VALUE_POLYNOMIAL]        = div_poly_poly,
			[VALUE_TRANSFER_FUNCTION] = div_poly_tf,
			[VALUE_NAN]               = op_with_nan,
    },
		[VALUE_TRANSFER_FUNCTION] = {
			[VALUE_NUMBER]            = div_tf_num,
			[VALUE_TENSOR]            = op_with_nan,
      [VALUE_POLYNOMIAL]        = div_tf_poly,
			[VALUE_TRANSFER_FUNCTION] = div_tf_tf,
			[VALUE_NAN]               = op_with_nan,
    },
		[VALUE_NAN] = {
			[VALUE_NUMBER]            = op_with_nan,
			[VALUE_COMPLEX]           = op_with_nan,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		} 
	},
	[OP_TMUL] = {
		[VALUE_TENSOR] = {
			[VALUE_TENSOR] = mul_tensor_tensor,
		}
	},
	[OP_POW] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER]  = pow_scalar_scalar,
			[VALUE_COMPLEX] = pow_scalar_scalar,
			[VALUE_TENSOR]  = broadcast_pow,
			[VALUE_NAN]     = op_with_nan,
		},
		[VALUE_COMPLEX] = {
			[VALUE_NUMBER]  = pow_scalar_scalar,
			[VALUE_COMPLEX] = pow_scalar_scalar,
			[VALUE_TENSOR]  = broadcast_pow,
			[VALUE_NAN]     = op_with_nan,
		},
		[VALUE_TENSOR] = {
			[VALUE_NUMBER]  = broadcast_pow,
			[VALUE_COMPLEX] = broadcast_pow,
			[VALUE_TENSOR]  = broadcast_pow,
			[VALUE_NAN]     = op_with_nan,
		},
		[VALUE_POLYNOMIAL] = {
			[VALUE_NUMBER]  = pow_poly_scalar,
			[VALUE_NAN]     = op_with_nan,
		},
		[VALUE_TRANSFER_FUNCTION] = {
			[VALUE_NUMBER]  = pow_tf_scalar,
			[VALUE_NAN]     = op_with_nan,
		},
		[VALUE_NAN] = {
			[VALUE_NUMBER]            = op_with_nan,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = op_with_nan,
		} 
	},

	// Comparisons

	[OP_DBL_EQ] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER]  = eq_scalar_scalar,
			[VALUE_COMPLEX] = eq_scalar_scalar,
			[VALUE_BOOLEAN] = eq_boolean,
		},
		[VALUE_COMPLEX] = {
			[VALUE_NUMBER]  = eq_scalar_scalar,
			[VALUE_COMPLEX] = eq_scalar_scalar,
			[VALUE_BOOLEAN] = eq_boolean,
		},
		[VALUE_BOOLEAN] = {
			[VALUE_NUMBER]            = eq_boolean,
			[VALUE_COMPLEX]           = eq_boolean,
			[VALUE_BOOLEAN]           = eq_boolean,
			[VALUE_TENSOR]            = op_with_nan,
			[VALUE_POLYNOMIAL]        = op_with_nan,
			[VALUE_TRANSFER_FUNCTION] = op_with_nan,
			[VALUE_NAN]               = eq_boolean,
		},
		[VALUE_TENSOR] = {
			[VALUE_BOOLEAN] = op_with_nan,
			[VALUE_TENSOR]  = eq_tensor_tensor,
		},
		[VALUE_POLYNOMIAL] = {
			[VALUE_BOOLEAN] = op_with_nan,
		},
		[VALUE_TRANSFER_FUNCTION] = {
			[VALUE_BOOLEAN] = op_with_nan,
		},
		[VALUE_NAN] = {
			[VALUE_BOOLEAN] = eq_boolean,
		},
		[VALUE_STRING] = {
			[VALUE_STRING] = eq_str_str,
		}
	},

	[OP_LT] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER] = lt_num_num,
		}
	},

	[OP_GT] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER] = gt_num_num,
		}
	},

	[OP_GEQ] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER] = geq_num_num,
		}
	},

	[OP_LEQ] = {
		[VALUE_NUMBER] = {
			[VALUE_NUMBER] = leq_num_num,
		}
	},

	// Logical

	[OP_AND] = {
		[VALUE_NUMBER] = {
			[VALUE_BOOLEAN] = and_boolean,
		},
		[VALUE_COMPLEX] = {
			[VALUE_BOOLEAN] = and_boolean,
		},
		[VALUE_BOOLEAN] = {
			[VALUE_NUMBER]  = and_boolean,
			[VALUE_COMPLEX] = and_boolean,
			[VALUE_BOOLEAN] = and_boolean,
		}
	},
	[OP_OR] = {
		[VALUE_NUMBER] = {
			[VALUE_BOOLEAN] = or_boolean,
		},
		[VALUE_COMPLEX] = {
			[VALUE_BOOLEAN] = or_boolean,
		},
		[VALUE_BOOLEAN] = {
			[VALUE_NUMBER]  = or_boolean,
			[VALUE_COMPLEX] = or_boolean,
			[VALUE_BOOLEAN] = or_boolean,
		}
	},

};


//====================================
//
//   Native functions
//
//====================================

//------------ System ------------

Value native_assert(NATIVE_PARAMS){ 
  *silent    = 1;
	Value cond = argv[0];
	Value msg  = argv[1];
	if(msg.valueType != VALUE_STRING){
		runtime_error(e, "Second argument must be a string");
		(e->run_stats->failed_asserts)++;
		return make_nan();
	}
	if(!as_boolean(&cond)){
		fprintf(stderr, "FAIL: %s: %s\n", script, msg.value.str);
		(e->run_stats->failed_asserts)++;
	}
  return make_boolean(as_boolean(&cond));
}

Value call_function(Arena *ta, Environment *e, char *script_path, const char *name,
										Value *fun, size_t argc, Value *args, size_t kwargc,
										KwArg *kwargs, int *silent);
Value native_apply(NATIVE_PARAMS){ 
	Value fn = argv[0];
	if(fn.valueType != VALUE_FUNCTION){
		runtime_error(e, "apply: first argument must be a function");
		return make_nan();
	}
	return call_function(a, e, script, fn_name(&fn), &fn, 1, &argv[1], 0, NULL, silent);
}


Value native_ls(NATIVE_PARAMS){ 
  env_list_variables(e);
  *silent = 1;
  return make_num(0);
}

void print_value(Arena *ta, Environment *e, Value *value);
static void print_value_bare(Arena *ta, Environment *e, Value *value);
Value native_print(NATIVE_PARAMS){ 
  Value val = argv[0];
    print_value_bare(a, e, &val);
    *silent = 1;
    return make_num(0);
}

int import_script(Arena *ta, Environment *e, char *importer, char *path);
int import_native_module(Environment *e, const char *name);
Value native_import(NATIVE_PARAMS){ 
  Value val = argv[0];
  if(val.valueType != VALUE_STRING){
		runtime_error(e, "Importing a module expects a string.");
    *silent = 1;
    return make_num(0);
  }
	if(import_native_module(e, val.value.str)){
		*silent = 1;
		return make_num(0);
	} 
  if(import_script(a, e, script, val.value.str) != 0){
		runtime_error(e, "Error importing script %s", val.value.str);
	}
  *silent = 1;
  return make_num(0);
}



// Views a Value as a 1-D-like real tensor. Returns 0 if it isn't one.
// This includes shapes that are 1-D-like, such as:
// (1,n), (n,1), (1,1,n), etc.
int as_real_vector(Arena *a, Value *v, double **data, size_t *n){
	if(v->valueType != VALUE_TENSOR)          return 0;
	Tensor *t = &v->value.tensor;
	if(t->dtype != DTYPE_REAL) return 0;

	size_t dim           = 0;
	size_t non_singleton = 0;
	for(size_t i = 0; i < t->ndim; i++){
		if(t->sizes[i] != 1) { dim = i; non_singleton++; }
	}
	if(non_singleton > 1) return 0; // This is a matrix

	*n            = t->count;
	size_t stride = t->strides[dim];
	// If the elements are adjacent or there aren't more than one,
	// no need to copy them!
	if(stride == 1 || t->count <= 1) { *data = t->data.re; return 1; }

	double *buf = arena_alloc(a, t->count * sizeof(double));
	if(!buf) return 0;
	// This is because if the tensor has a unique singleton dimension, say:
	// a: (1,1,n,1,1)
	// Then we need to map each index k to (0,0,k,0,0)
	// In other words, the offset will be 0 + 0 + k * stride + 0 + 0
	for(size_t k = 0; k < t->count; k++) buf[k] = t->data.re[k * stride];
	*data = buf;
	return 1;
}

// Wraps an existing buffer of n doubles as a 1-D real tensor (no copy).
Value make_real_vector(double *data, size_t n){
	Tensor t = {0};
	t.dtype      = DTYPE_REAL;
	t.data.re    = data;
	t.ndim       = 1;
	t.count      = n;
	t.sizes[0]   = n;
	t.strides[0] = 1;
	return make_tensor(t);
}

Value make_real_matrix(double *data, size_t nrow, size_t ncol){
	Tensor T = {0};
	T.dtype   = DTYPE_REAL;
	T.data.re = data;
	T.count   = nrow * ncol;
	T.ndim    = 2;
	T.sizes[0] = nrow; T.sizes[1] = ncol;
	T.strides[0] = ncol;  T.strides[1] = 1;
	
	return make_tensor(T);
}

typedef double         (*RealFn)       (double);
typedef double complex (*ComplexFn)    (double complex);
typedef double         (*RealComplexFn)(double complex);


Value lift_unary(Arena *a, Environment *e, const char *name, Value v, RealFn rf, ComplexFn cf, RealComplexFn rcf){
  switch(v.valueType){
    case VALUE_NUMBER: return make_num(rf(v.value.number));
    case VALUE_COMPLEX:
       {
         if(cf)  return make_complex(cf(v.value.complex_number));
         if(rcf) return make_num(rcf(v.value.complex_number));
         break;
       }
    case VALUE_TENSOR:
       {
          // Elementwise: the result keeps the input's sizes and strides, so
          // looping over the flat buffer is fine even for transposed views.
          Tensor *src = &v.value.tensor;
          DType out_dtype;
          if(src->dtype == DTYPE_REAL) out_dtype = DTYPE_REAL;
          else if(cf)                  out_dtype = DTYPE_COMPLEX;
          else if(rcf)                 out_dtype = DTYPE_REAL;
          else break;

          Tensor out = *src;
          out.dtype  = out_dtype;
          size_t elsize = out_dtype == DTYPE_REAL ? sizeof(double) : sizeof(double complex);
          void *buf = arena_alloc(a, src->count * elsize);
          if(buf == NULL){
            runtime_error(e, "%s: out of memory for %zu elements", name, src->count);
            return make_nan();
          }
          if(out_dtype == DTYPE_REAL) out.data.re = buf;
          else                        out.data.cx = buf;

          for(size_t i = 0; i < src->count; i++){
            if(src->dtype == DTYPE_REAL) out.data.re[i] = rf(src->data.re[i]);
            else if(cf)                  out.data.cx[i] = cf(src->data.cx[i]);
            else                         out.data.re[i] = rcf(src->data.cx[i]);
          }
          return make_tensor(out);
       }
    default: break;
  }
  runtime_error(e, "%s: unsupported argument type", name);
  return make_nan();
}


//------------ Math --------------

// These functions are here simply for compatibility purposes
double real_identity(double x)                 { return x; }
double real_zero(double x)                     { return 0.0; }
double real_arg(double x)                      { return atan2(0.0, x); }
double real_sqr(double x)                      { return x * x; }
double complex complex_sqr(double complex x)   { return x * x; }
double complex complex_log10(double complex x) { return clog(x) / clog(10); }

#define UNARY_NATIVE_MATHS_LIST                     \
      M(abs,   fabs,          NULL,          cabs)  \
      M(real,  real_identity, NULL,          creal) \
      M(imag,  real_zero,     NULL,          cimag) \
      M(arg,   real_arg,      NULL,          carg)  \
      M(log,   log,           clog,          NULL)  \
      M(log10, log10,         complex_log10, NULL)  \
      M(exp,   exp,           cexp,          NULL)  \
      M(sin,   sin,           csin,          NULL)  \
      M(cos,   cos,           ccos,          NULL)  \
      M(tan,   tan,           ctan,          NULL)  \
      M(asin,  asin,          casin,         NULL)  \
      M(acos,  acos,          cacos,         NULL)  \
      M(atan,  atan,          catan,         NULL)  \
      M(sinh,  sinh,          csinh,         NULL)  \
      M(cosh,  cosh,          ccosh,         NULL)  \
      M(tanh,  tanh,          ctanh,         NULL)  \
      M(asinh, asinh,         casinh,        NULL)  \
      M(acosh, acosh,         cacosh,        NULL)  \
      M(atanh, atanh,         catanh,        NULL)  \
      M(floor, floor,         NULL,          NULL)  \
      M(ceil,  ceil,          NULL,          NULL)  \
      M(round, round,         NULL,          NULL)  \
      M(sqr,   real_sqr,      complex_sqr,   NULL)  \
      M(sqrt,  sqrt,          csqrt,         NULL)

#define M(name, rf, cf, rcf) \
  Value native_##name(NATIVE_PARAMS){  \
   return lift_unary(a, e, #name, argv[0], rf, cf, rcf); \
  } 
  UNARY_NATIVE_MATHS_LIST
#undef M

Value native_range(NATIVE_PARAMS){    
	Value from_val = argv[0];
	Value to_val   = argv[1];
	if(from_val.valueType != VALUE_NUMBER || to_val.valueType != VALUE_NUMBER){
		runtime_error(e, "Expected 2 real numbers. Example: range(1,5) = [1,2,3,4]");
		return make_nan();
	}
	int from = floor(from_val.value.number);
	int to   = ceil(to_val.value.number);
	int n    = to - from;
	int nele = abs(n);

	Tensor t;
	size_t sizes[MAX_DIMS] = {0};
	sizes[0] = nele;
	if(tensor_init(a, &t, 1, sizes, DTYPE_REAL) != 0){
		runtime_error(e, "range: not enough memory for %d elements", nele);
		return make_nan();
	}

	int step = (from < to) - (from > to);

	for(int i = 0; i < nele; i++) {
		t.data.re[i] = from + (i * step);
	}

	return make_tensor(t);
}

Value native_linspace(NATIVE_PARAMS){    
	Value from_val  = argv[0];
	Value to_val    = argv[1];
	if(
      from_val.valueType  != VALUE_NUMBER   ||
      to_val.valueType    != VALUE_NUMBER
      ){
		runtime_error(e, "linspace: from and to must be numbers");
		return make_nan();
	}

	double steps_val;
	if(!get_opt_number(e, "linspace", argc, argv, 2, "num_points", 50, &steps_val)) return make_nan();

  if(!isfinite(steps_val) || steps_val != floor(steps_val)) {
		runtime_error(e, "linspace: number of points must be a whole number (got %g)", steps_val);
		return make_nan();
  }
  if(!(steps_val <= 1e7)){
		runtime_error(e, "linspace: number of points is too high");
		return make_nan();
  }
  if(steps_val < 0) {
		runtime_error(e, "linspace: number of points can't be negative");
		return make_nan();
  }

	double from  = from_val.value.number;
	double to    = to_val.value.number;
	int n_points = ceil(steps_val);
	double dx    = (to - from) / (n_points - 1.0);

	Tensor t;
	size_t sizes[MAX_DIMS];
	sizes[0] = n_points;
	if(tensor_init(a, &t, 1, sizes, DTYPE_REAL) != 0){
    runtime_error(e, "linspace: not enough memory for %d points", n_points); 
    return make_nan(); 
	}

	if(n_points == 0) return make_tensor(t);
	if(n_points == 1) {
		t.data.re[0] = from;
		return make_tensor(t);
	}

	for(int i = 0; i < n_points; i++) {
		t.data.re[i] = from + (i * dx);
	}
  t.data.re[n_points - 1] = to;

	return make_tensor(t);
}

Value native_len(NATIVE_PARAMS){ 
  Value val = argv[0];
  if(
      val.valueType != VALUE_TENSOR &&
      val.valueType != VALUE_TUPLE  &&
      val.valueType != VALUE_STRING
    )
  {
    runtime_error(e, "len: expected an array, a tuple or a string");
    return make_nan();
  }

  if(val.valueType == VALUE_TENSOR) return make_num(val.value.tensor.count);
  if(val.valueType == VALUE_TUPLE) return make_num(val.value.tuple.size);
  if(val.valueType == VALUE_STRING) return make_num(utf8_width(val.value.str));
  return make_num(0);
}

Value native_push(NATIVE_PARAMS){ 
  Value cont = argv[0];
  Value val  = argv[1];

	if(cont.valueType == VALUE_TUPLE){
		Tuple *tuple = &cont.value.tuple;
		size_t len   = tuple->size + 1;
		Value *items = arena_alloc(a, len * sizeof(Value));
		for(size_t i = 0; i < tuple->size; i++) items[i] = tuple->items[i];
		items[tuple->size] = val;
		Tuple new_tuple = {
			.items = items,
			.size  = len
		};
		return make_tuple(new_tuple);
	}

  if(
      cont.valueType != VALUE_TENSOR ||
      (val.valueType != VALUE_NUMBER && val.valueType != VALUE_COMPLEX)
    )
  {
    runtime_error(e, "push: expected an array or a tuple");
    return make_nan();
  }
	if(cont.value.tensor.ndim != 1){
    runtime_error(e, "push: expected a 1D array");
    return make_nan();
	}

	Tensor new_t;
	Tensor old_t           = cont.value.tensor;
	size_t sizes[MAX_DIMS] = {0};
	size_t len             = old_t.count + 1;
	sizes[0]               = len;

	DType dtype = (val.valueType == VALUE_COMPLEX || old_t.dtype == DTYPE_COMPLEX)
									? DTYPE_COMPLEX 
									: DTYPE_REAL;

	if(tensor_init(a, &new_t, old_t.ndim, sizes, dtype) != 0){
    runtime_error(e, "push: not enough memory");
    return make_nan();
	}

	for(size_t i = 0; i < old_t.count; i++){
		if(dtype == DTYPE_REAL){
			new_t.data.re[i] = old_t.data.re[i];
		}else{
			new_t.data.cx[i] = tensor_get_cx(&old_t, i);
		}
	}
	if(dtype == DTYPE_REAL){
		new_t.data.re[old_t.count] = val.value.number;
	}else{
		new_t.data.cx[old_t.count] = val.valueType == VALUE_COMPLEX
		                             ? val.value.complex_number
		                             : val.value.number;
	}

  return make_tensor(new_t);
}

// ------------- Plotting ------------

static double *log10_copy(Arena *a, const double *v, size_t n){
  double *out = arena_alloc(a, n * sizeof(double));
  for(size_t i = 0; i < n; i++) out[i] = v[i] > 0 ? log10(v[i]) : NAN;
  return out;
}

static const char *const SCALES[] = { 
  "linear",
  "log",
  NULL 
};
bool plot_prepare(
		Arena *a,
		Environment *e,
		const char *fn,
		size_t argc,
		Value *argv,
		size_t kwargc,
		KwArg *kwargs,
		size_t style_idx,
		PlotData *data,
		PlotLayout *layout
	)
{
	Value x_val = argv[0];
	if(x_val.valueType != VALUE_TENSOR){
		runtime_error(e, "%s requires the x value to be an array", fn);
		return false;
	}
	if(x_val.value.tensor.dtype != DTYPE_REAL){
		runtime_error(e, "%s: complex values are not supported", fn);
		return false;
	}

	size_t selected_style_idx;
	if(!get_opt_choice(e, fn, argc, argv, style_idx, "style", PLOT_STYLES, PLOT_LINES, &selected_style_idx) ) return false;

  size_t selected_xscale_idx;
  if(!kwarg_choice(e, fn, kwargc, kwargs, "xscale", SCALES, 0, &selected_xscale_idx)) return false;
  size_t selected_yscale_idx;
  if(!kwarg_choice(e, fn, kwargc, kwargs, "yscale", SCALES, 0, &selected_yscale_idx)) return false;

	double *xs, *ys;
	size_t  nx,  ny;
	if(!as_real_vector(a, &x_val, &xs, &nx)){
		runtime_error(e, "%s: expected x to be a 1D array", fn);
		return false;
	}


	Value *y_vals = NULL;
	size_t n = 0;
	if(argv[1].valueType == VALUE_TUPLE){
		y_vals = argv[1].value.tuple.items;
		n      = argv[1].value.tuple.size;
	}else if(argv[1].valueType == VALUE_TENSOR){
		y_vals = &argv[1];
		n      = 1;
	}else{
		runtime_error(e, "%s requires the y value to be a tuple of arrays or an array", fn);
		return false;
	}

  // X Log transform

  double *xs_final = xs;
  if(selected_xscale_idx == 1) xs_final = log10_copy(a, xs, nx);

	PlotSeries *series = arena_alloc(a, n * sizeof(PlotSeries));
	for(size_t i = 0; i < n; i++){
		// Helpful error messages
		char who[32];
		if(n > 1) snprintf(who, sizeof(who), "y element %zu", i);
		else      snprintf(who, sizeof(who), "y");

		Value y_val = y_vals[i];
		if(y_val.valueType != VALUE_TENSOR){
			runtime_error(e, "%s: %s is not an array", fn, who);
			return false;
		}
		if(y_val.value.tensor.dtype != DTYPE_REAL){
			runtime_error(e, "%s: %s contains complex values", fn, who);
			return false;
		}
		if(!as_real_vector(a, &y_val, &ys, &ny)){
			runtime_error(e, "%s: %s must be a 1D array", fn, who);
			return false;
		}
		if(nx != ny){
			runtime_error(e, "%s: %s has length %zu, expected %zu",
					fn, who, y_val.value.tensor.count, x_val.value.tensor.count);
			return false;
		}

    // Y Log transform

    double *ys_final = ys;
    if(selected_yscale_idx == 1) ys_final = log10_copy(a, ys, ny);

		series[i].x_data     = xs_final;
		series[i].y_data     = ys_final;
		series[i].num_points = nx;
		series[i].style      = (PlotStyle)selected_style_idx;
	}

	*data = (PlotData) { 
    .series     = series,
    .num_series = n ,
    .x_log      = selected_xscale_idx == 1,
    .y_log      = selected_yscale_idx == 1,
  };

	if(!kwarg_string(e, fn, kwargc, kwargs, "title", &data->title)) return false;
	if(!kwarg_string(e, fn, kwargc, kwargs, "xlabel", &data->x_label)) return false;
	if(!kwarg_string(e, fn, kwargc, kwargs, "ylabel", &data->y_label)) return false;

	// Legend

	const Value *names = kwarg_get(kwargc, kwargs, "names");
	if(names != NULL){
		if(names->valueType == VALUE_STRING){ // Accept a single string
			if(n != 1){
				runtime_error(e, "%s: the number of names (1) must be equal to the number of series (%zu)", fn, n);
				return false;
			}
			series[0].name = names->value.str;
		}else if(names->valueType == VALUE_TUPLE){
			size_t num_names = names->value.tuple.size;
			if(n != num_names){
				runtime_error(e, "%s: the number of names (%zu) must be equal to the number of series (%zu)", fn, num_names, n);
				return false;
			}
			for(size_t i = 0; i < n; i++) {
				if(names->value.tuple.items[i].valueType != VALUE_STRING){
					runtime_error(e, "%s: name at index %zu is not a string", fn, i);
					return false;
				}
				series[i].name = names->value.tuple.items[i].value.str;
			}
		}else{
			runtime_error(e, "%s: names must be a string or a tuple of strings", fn);
			return false;
		}
	}

	if(!plot_layout(data, layout)){
		runtime_error(e, "%s: no finite points to plot", fn);
		return false;
	}

	return true;
}

static const char *const PLOT_KWARGS[] = { 
  "title",
  "xlabel",
  "ylabel",
  "names",
  "xscale",
  "yscale",
  NULL 
};
Value native_plot(NATIVE_PARAMS){
	*silent = 1;
	PlotData data; PlotLayout layout;
	if(!plot_prepare(a, e, "plot", argc, argv, kwargc, kwargs, 2, &data, &layout)) return make_nan();
	plot_braille(a, stdout, &data, &layout, 60, 15);
	return make_num(0);
}

Value native_plot_svg(NATIVE_PARAMS){
	*silent = 1;
	PlotData data; PlotLayout layout;

	if(argv[2].valueType != VALUE_STRING){
		runtime_error(e, "plot_svg: expected third argument to be a string");
		return make_nan();
	}
	if(!plot_prepare(a, e, "plot_svg", argc, argv, kwargc, kwargs, 3, &data, &layout)) return make_nan();

	const char *path = argv[2].value.str;
  FILE *f = fopen(path, "w");
	if(f == NULL){
		runtime_error(e, "plot_svg: cannot open '%s': %s", path, strerror(errno));
		return make_nan();
	}
	plot_svg(f, &data, &layout, 640, 400);
	fclose(f);
	return make_num(0);
}

Value native_show(NATIVE_PARAMS){
	*silent = 1;
	PlotData data; PlotLayout layout;
	char path[1024];
	FILE *out;
	if(!plot_prepare(a, e, "show", argc, argv, kwargc, kwargs, 2, &data, &layout)) return make_nan();

	if((out = platform_temp_file(".svg", path, sizeof(path))) == NULL){
		runtime_error(e, "show: cannot create temporary file.");
		return make_nan();
	}

	plot_svg(out, &data, &layout, 640, 400);
	fclose(out);

	if(getenv("AKTUA_NO_VIEWER")) return make_num(0);
	if(!platform_open_file(path)){
		fprintf(stderr, "show: plot saved to %s, but no viewer could be opened\n", path);
	}
	return make_num(0);
}


// ------------- Arrays and Tensors ------------


typedef double (*ReducerFn)(double acc, double x);
double reducer_max(double acc, double x) { return x > acc ? x : acc; }
double reducer_min(double acc, double x) { return x < acc ? x : acc; }
double reducer_sum(double acc, double x) { return x + acc; }
double reducer_prod(double acc, double x) { return x * acc; }

Value reduce(Environment *e, const char *name, ReducerFn reducer, Value val, double init, bool emtpy_ok){
  if(val.valueType == VALUE_NUMBER) return make_num(val.value.number);
  if(val.valueType != VALUE_TENSOR || val.value.tensor.dtype != DTYPE_REAL){
    runtime_error(e, "%s expects a real array", name);
    return make_nan();
  }
  // Order doesn't matter for these reducers, so the flat buffer works for any shape
  size_t size = val.value.tensor.count;
  if(size == 0 && !emtpy_ok){
    runtime_error(e, "%s: array can't be empty.", name);
    return make_nan();
  }
  double acc = init;
  for(size_t i = 0; i < size; i++){
    double v = val.value.tensor.data.re[i];
    if(isnan(v)) return make_num(NAN);
    acc = reducer(acc, v);
  }
  return make_num(acc);
}

#define NATIVE_REDUCER_LIST                  \
  R(max,  reducer_max,  -INFINITY, false)    \
  R(min,  reducer_min,  INFINITY,  false)    \
  R(sum,  reducer_sum,  0.0,       true)     \
  R(prod, reducer_prod, 1.0,       false)

#define R(name, reducer_fn, init, empty_ok)                                                        \
Value native_##name(NATIVE_PARAMS) \
{                                                                                                  \
    return reduce(e, #name, reducer_fn, argv[0], init, empty_ok);                                  \
}
  NATIVE_REDUCER_LIST
#undef R

Value native_mean(NATIVE_PARAMS){
  Value total = reduce(e, "mean", reducer_sum, argv[0], 0.0, false);
  if(total.valueType != VALUE_NUMBER || argv[0].valueType != VALUE_TENSOR) return total;
  return make_num(total.value.number / argv[0].value.tensor.count);
}       

Value native_eye(NATIVE_PARAMS){
  Value n_val = argv[0];
	if(n_val.valueType != VALUE_NUMBER){
		runtime_error(e, "eye: argument must be a number");
		return make_nan();
	}
	size_t n = floor(n_val.value.number);
	size_t sizes[MAX_DIMS] = {0};
	sizes[0] = n;
	sizes[1] = n;

	Tensor t;
	if(tensor_init(a, &t, 2, sizes, DTYPE_REAL) != 0) {
		runtime_error(e, "eye: not enough memory to allocate matrix");
		return make_nan();
	}

	size_t indices[MAX_DIMS] = {0};
	for(size_t i = 0; i < n; i++){
		indices[0] = i;
		indices[1] = i;
		t.data.re[tensor_get_offset(&t, indices)] = 1.0;
	}

  return make_tensor(t);
}

// diag(v, k = 0)  -> square matrix with the vector v on the k-th diagonal
//                    (a scalar counts as a 1-element vector, as in MATLAB)
// diag(M, k = 0)  -> the k-th diagonal of the matrix M, as a vector
// k > 0 is above the main diagonal, k < 0 below it.
Value native_diag(NATIVE_PARAMS){
	Value x_val = argv[0];

	double k_val;
	if(!get_opt_number(e, "diag", argc, argv, 1, "index", 0, &k_val)) return make_nan();
	if(!isfinite(k_val) || k_val != floor(k_val)){
		runtime_error(e, "diag: index must be a whole number (got %g)", k_val);
		return make_nan();
	}
	long k = (long)k_val;
	size_t row_off = k < 0 ? (size_t)(-k) : 0;
	size_t col_off = k > 0 ? (size_t)k    : 0;

	// Extract a diagonal from a matrix
	if(x_val.valueType == VALUE_TENSOR && x_val.value.tensor.ndim == 2){
		Tensor m    = x_val.value.tensor;
		size_t rows = m.sizes[0], cols = m.sizes[1];
		size_t n    = 0;
		if(row_off < rows && col_off < cols){
			size_t r = rows - row_off, c = cols - col_off;
			n = r < c ? r : c;
		}
		size_t sizes[MAX_DIMS] = {0};
		sizes[0] = n;
		Tensor t;
		if(tensor_init(a, &t, 1, sizes, m.dtype) != 0){
			runtime_error(e, "diag: not enough memory");
			return make_nan();
		}
		size_t indices[MAX_DIMS] = {0};
		for(size_t i = 0; i < n; i++){
			indices[0] = i + row_off;
			indices[1] = i + col_off;
			size_t off = tensor_get_offset(&m, indices);
			if(m.dtype == DTYPE_REAL) t.data.re[i] = m.data.re[off];
			else                      t.data.cx[i] = m.data.cx[off];
		}
		return make_tensor(t);
	}

	// Build a matrix from a vector (scalars are 1-element vectors)
	Tensor scalar;
	Tensor *v;
	if(x_val.valueType == VALUE_NUMBER || x_val.valueType == VALUE_COMPLEX){
		size_t one[MAX_DIMS] = {1};
		DType sdtype = x_val.valueType == VALUE_COMPLEX ? DTYPE_COMPLEX : DTYPE_REAL;
		if(tensor_init(a, &scalar, 1, one, sdtype) != 0){
			runtime_error(e, "diag: not enough memory");
			return make_nan();
		}
		if(sdtype == DTYPE_REAL) scalar.data.re[0] = x_val.value.number;
		else                     scalar.data.cx[0] = x_val.value.complex_number;
		v = &scalar;
	}else if(x_val.valueType == VALUE_TENSOR && x_val.value.tensor.ndim == 1){
		v = &x_val.value.tensor;
	}else{
		runtime_error(e, "diag: expected a number, a vector or a matrix");
		return make_nan();
	}
	size_t n    = v->count;
	DType dtype = v->dtype;

	size_t dim = n + row_off + col_off;
	if(!((double)dim * dim <= 1e8)){
		runtime_error(e, "diag: matrix is too large (%zux%zu)", dim, dim);
		return make_nan();
	}
	size_t sizes[MAX_DIMS] = {0};
	sizes[0] = dim;
	sizes[1] = dim;
	Tensor t;
	if(tensor_init(a, &t, 2, sizes, dtype) != 0){
		runtime_error(e, "diag: not enough memory to allocate matrix");
		return make_nan();
	}

	size_t indices[MAX_DIMS] = {0};
	for(size_t i = 0; i < n; i++){
		indices[0] = i + row_off;
		indices[1] = i + col_off;
		size_t off = tensor_get_offset(&t, indices);
		if(dtype == DTYPE_REAL) t.data.re[off] = v->data.re[i * v->strides[0]];
		else                    t.data.cx[off] = v->data.cx[i * v->strides[0]];
	}
	return make_tensor(t);
}

Value native_zeros(NATIVE_PARAMS){
  Value sizes_val = argv[0];
	if(sizes_val.valueType != VALUE_TENSOR){
		runtime_error(e, "zeros: argument must be an array");
		return make_nan();
	}
	Tensor sizes_tensor = sizes_val.value.tensor;
	if(sizes_tensor.ndim != 1){
		runtime_error(e, "zeros: expected a 1-dimensional array");
		return make_nan();
	}
	if(sizes_tensor.count == 0 || sizes_tensor.count > MAX_DIMS || sizes_tensor.dtype != DTYPE_REAL){
		runtime_error(e, "zeros: expected between 1 and %d real sizes", MAX_DIMS);
		return make_nan();
	}
	size_t sizes[MAX_DIMS] = {0};
	for(size_t i = 0; i < sizes_tensor.count; i++) sizes[i] = floor(sizes_tensor.data.re[i]);

	Tensor t;
	if(tensor_init(a, &t, sizes_tensor.count, sizes, DTYPE_REAL) != 0){
		runtime_error(e, "zeros: not enough memory to allocate matrix");
		return make_nan();
	}
	for(size_t i = 0; i < t.count; i++) t.data.re[i] = 0.0;
  return make_tensor(t);
}

Value native_ones(NATIVE_PARAMS){
  Value sizes_val = argv[0];
	if(sizes_val.valueType != VALUE_TENSOR){
		runtime_error(e, "ones: argument must be an array");
		return make_nan();
	}
	Tensor sizes_tensor = sizes_val.value.tensor;
	if(sizes_tensor.ndim != 1){
		runtime_error(e, "ones: expected a 1-dimensional array");
		return make_nan();
	}
	if(sizes_tensor.count == 0 || sizes_tensor.count > MAX_DIMS || sizes_tensor.dtype != DTYPE_REAL){
		runtime_error(e, "ones: expected between 1 and %d real sizes", MAX_DIMS);
		return make_nan();
	}
	size_t sizes[MAX_DIMS] = {0};
	for(size_t i = 0; i < sizes_tensor.count; i++) sizes[i] = floor(sizes_tensor.data.re[i]);

	Tensor t;
	if(tensor_init(a, &t, sizes_tensor.count, sizes, DTYPE_REAL) != 0){
		runtime_error(e, "ones: not enough memory to allocate matrix");
		return make_nan();
	}
	for(size_t i = 0; i < t.count; i++) t.data.re[i] = 1.0;
  return make_tensor(t);
}

// ------------- Polynomials ------------

Value native_poly(NATIVE_PARAMS){ 
  Value val = argv[0];
	double *coeffs;
	size_t num_coeffs;
	if(!as_real_vector(a, &val, &coeffs, &num_coeffs)){
		runtime_error(e, "poly: Expected a 1-D-like array of coefficients");
		return make_nan();
	}
	Polynomial p = poly_new(a, coeffs, num_coeffs);
	poly_update_degree(&p);
	return make_poly(p);
}
Value native_polymod(NATIVE_PARAMS){ 
  Value first = argv[0];
  Value second = argv[1];
  if(first.valueType == VALUE_POLYNOMIAL && second.valueType == VALUE_POLYNOMIAL){
    Polynomial rem;
    if(poly_divmod(a, first.value.poly, second.value.poly, NULL, &rem) != 0) {
			runtime_error(e, "polymod: division by the zero polynomial");
			return make_nan();
		}
    return make_poly(rem);
  }
	runtime_error(e, "Unsupported operation, expected a polynomial!");
  return make_nan();
}
Value native_polydiv(NATIVE_PARAMS){ 
  Value first = argv[0];
  Value second = argv[1];
	if(first.valueType == VALUE_POLYNOMIAL && second.valueType == VALUE_POLYNOMIAL){
		Polynomial div;
		if(poly_divmod(a, first.value.poly, second.value.poly, &div, NULL) != 0){ 
			runtime_error(e, "polydiv: division by the zero polynomial");
			return make_nan();
		}
		return make_poly(div);
	}
  runtime_error(e, "Unsupported operation, expected a polynomial!");
  return make_nan();
}
Value native_polygcd(NATIVE_PARAMS){ 
  Value first = argv[0];
  Value second = argv[1];
  if(first.valueType == VALUE_POLYNOMIAL && second.valueType == VALUE_POLYNOMIAL){
    Polynomial gcd = poly_gcd(a, first.value.poly, second.value.poly);
    return make_poly(gcd);
  }
  runtime_error(e, "Unsupported operation, expected a polynomial!");
  return make_nan();
}

Value native_poles(NATIVE_PARAMS){ 
	TransferFunction tf;
	if(!as_tf(a, &argv[0], &tf)){
		runtime_error(e, "poles: expected a transfer function or a number");
		return make_nan();
	}
	double complex *roots = tf_poles(a, tf);

	Value *values = arena_alloc(a, tf.den.deg * sizeof(Value));
	for(size_t i = 0; i < tf.den.deg; i++){ values[i] = make_complex(roots[i]); }

	Tuple t = {
		.size = tf.den.deg,
		.items = values,
	};
	return make_tuple(t);
}

// Checks the (G, t) arguments shared by impulse() and step().
// t must be an array of non-decreasing times.
static int check_response_args(
		Arena *a,
		Environment *e,
		const char *name,
		Value *argv,
		TransferFunction *tf,
		double **ts,
		size_t *n
	)
{
	if(!as_tf(a, &argv[0], tf)){
		runtime_error(e, "%s expects a system (transfer function, polynomial or number) and an array of times", name);
		return 0;
	}
	if(!as_real_vector(a, &argv[1], ts, n)){
		runtime_error(e, "%s expects a system (transfer function, polynomial or number) and an array of times", name);
		return 0;
	}
	for(size_t i = 1; i < *n; i++){
		if(!((*ts)[i] >= (*ts)[i - 1])){
			runtime_error(e, "%s: times must be non-decreasing (t[%zu] = %g comes after %g)", name, i, (*ts)[i], (*ts)[i - 1]);
			return 0;
		}
	}
	return 1;
}

Value native_impulse(NATIVE_PARAMS){
	TransferFunction tf;
	double *ts;
	size_t n;
	if(!check_response_args(a, e, "impulse", argv, &tf, &ts, &n)) return make_nan();

	// DT response
	if(tf.Ts > 0){
		double *y = dt_response_at(a, e, tf, ts, n, false);
		if(!y) return make_nan();
		return make_real_vector(y, n);
	}

	double *y = impulse_response(a, e, tf, ts, n);
	if(!y) return make_nan();
	return make_real_vector(y, n);
}

Value native_step(NATIVE_PARAMS){
	TransferFunction tf;
	double *ts;
	size_t n;
	if(!check_response_args(a, e, "step", argv, &tf, &ts, &n)) return make_nan();

	if(!as_real_vector(a, &argv[1], &ts, &n)){
		runtime_error(e, "step: expected a real vector");
		return make_nan();
	}

	// DT response
	if(tf.Ts > 0){
		double *y = dt_response_at(a, e, tf, ts, n, true);
		if(!y) return make_nan();
		return make_real_vector(y, n);
	}


	double *y = step_response(a, e, tf, ts, n);
	if(!y) return make_nan();
	return make_real_vector(y, n);
}

Value native_zvar(NATIVE_PARAMS){ 
  Value ts_val = argv[0];
	if(ts_val.valueType != VALUE_NUMBER){
		runtime_error(e, "zvar: expected a sampling time");
		return make_nan();
	}

	double Ts = ts_val.value.number;

	if(Ts <= 0){
		runtime_error(e, "zvar: sampling time must be > 0");
		return make_nan();
	}

	double num_coeffs[]     = {0.0, 1.0};
	size_t num_coeffs_count = 2;
	double den_coeffs[]     = {1.0};
	size_t den_coeffs_count = 1;
	Polynomial pnum         = poly_new(a, num_coeffs, num_coeffs_count);
	Polynomial pden         = poly_new(a, den_coeffs, den_coeffs_count);
	TransferFunction ztf = {
		.num = pnum,
		.den = pden,
		.Ts =  ts_val.value.number
	};
	return make_transfer_function(ztf);
}

Value native_complex(NATIVE_PARAMS){ 
	Value re = argv[0];
	Value im = argv[1];
	if(re.valueType != VALUE_NUMBER || im.valueType != VALUE_NUMBER){
		runtime_error(e, "Expected 2 real numbers. Example: complex(1,2) = 1 + 2*j");
		return make_nan();
	}
	return make_complex(re.value.number + I * im.value.number);
}



#define NATIVE_FNS_LIST                   \
        N(assert,     2)                  \
        N(apply,      2)                  \
        N(ls,         0)                  \
        N(print,      1)                  \
        N(import,     1)                  \
        N(complex,    2)                  \
        UNARY_NATIVE_MATHS_LIST           \
        NATIVE_REDUCER_LIST               \
        N(range,      2)                  \
        NV(linspace,  2, 3)               \
        N(len,        1)                  \
        N(push,       2)                  \
        N(mean,       1)                  \
        N(eye,        1)                  \
        NV(diag,      1, 2)               \
        N(zeros,      1)                  \
        N(ones,       1)                  \
        NVK(plot,     2, 3, PLOT_KWARGS ) \
        NVK(plot_svg, 3, 4, PLOT_KWARGS ) \
        NVK(show,     2, 3, PLOT_KWARGS ) \
        N(poly,       1)                  \
        N(polymod,    2)                  \
        N(polydiv,    2)                  \
        N(polygcd,    2)                  \
        N(poles,      1)                  \
        N(impulse,    2)                  \
        N(step,       2)                  \
        N(zvar,       1)
#define N(name, argc) { #name, native_##name, argc, argc, NULL, IR_NONE },
#define NV(name, argc_min, argc_max) { #name, native_##name, argc_min, argc_max, NULL, IR_NONE },
#define NVK(name, argc_min, argc_max, kws) { #name, native_##name, argc_min, argc_max, kws, IR_NONE},
#define M(name, rf, cf, rcf) N(name, 1)
#define R(name, reducer_fn, init, empty_ok) N(name, 1)
static const NativeFn natives[] = { NATIVE_FNS_LIST };
#undef M
#undef N
#undef NV
#undef NVK
#undef R

const char *fn_name(Value *fn){
	if(fn->value.fun.kind == FN_NATIVE){
		return fn->value.fun.native_data.native->name;
	}else{
		return fn->value.fun.definition->as.fn_def.id;
	}
}

//==============================
//
//   Postfix operations
//
//==============================

typedef Value (*PostfixFn)(Arena *a, Environment *e, Value *target);
typedef struct {
	PostfixFn  fn;
	const char *name;
} PostfixFnInfo;

Value postfix_shape(Arena *a, Environment *e, Value *target){
	if(target->valueType != VALUE_TENSOR){
		runtime_error(e, "shape: expected a tensor");
		return make_nan();
	}
	size_t ndim   = target->value.tensor.ndim;
	double *sizes = arena_alloc(a, ndim * sizeof(double));
	for(size_t i  = 0; i < ndim; i++) sizes[i] = target->value.tensor.sizes[i];
	Value shape   = make_real_vector(sizes, ndim);
	return shape;
}

Value postfix_T(Arena *a, Environment *e, Value *target){
	if(target->valueType != VALUE_TENSOR){
		runtime_error(e, "T: expected a tensor");
		return make_nan();
	}
	size_t ndim   = target->value.tensor.ndim;
	if(ndim == 1){
		Tensor col     = target->value.tensor;
		col.ndim       = 2;
		col.sizes[1]   = 1;
		col.strides[1] = 0;
		return make_tensor(col);
	}
	if(ndim != 2){
		runtime_error(e, "T: expected 2 dimensions");
		return make_nan();
	}
	Tensor new_t = clone_tensor(a, &target->value.tensor);
	tensor_swap_axes(&new_t, 0, 1);
	return make_tensor(new_t);
}



#define POSTFIX_FN_LIST \
	N(shape)              \
	N(T)

#define N(x) { postfix_##x, #x },
const PostfixFnInfo postfix_fn_list[] = {
		POSTFIX_FN_LIST
};
#undef N


//==============================
//
//   Expression  evaluation
//
//==============================


Value resolve_variable(Arena *a, Environment *e, Value *literal){
	if(literal->valueType == VALUE_STRING){
		return *literal;
	}
	Variable *var = env_find_variable(e, literal->value.str);
	if(!var) {
		runtime_error(e, "Undefined variable %s", literal->value.str);
		return make_nan();
	}
	return *var->value;
}

// Evaluation

typedef enum {
	EXEC_OK,
	EXEC_ERROR,
	EXEC_BREAK,
	EXEC_CONTINUE,
	EXEC_RETURN,
} ExecStatus;

ExecStatus eval_stmt(Arena* ta, Environment *e, char *script_path, AST *stmt, Value *result_out);
Value eval_expr(Arena *a, Environment *e, char *script_path, AST *expr, int *silent);
ExecStatus eval_block( Arena *a, Environment *e, char *script_path, AST *first, Value *result_out);

Value eval_unop(Arena *a, Environment *e, AST *op, Value *arg_given){
	Value *arg  = arg_given;

	if(arg->valueType == VALUE_ID){
		*arg = resolve_variable(a, e, arg);
	}

	if( op->as.binop.op >= OP_TYPE_LIST_COUNT ||
			arg->valueType >= VALUE_TYPE_COUNT
			)
	{
		return make_nan();
	}

	Value tmp;
	if(op_is_arithmetic(op->as.binop.op) && arg->valueType == VALUE_BOOLEAN){
		tmp = promote_bool_to_number(arg);
		arg = &tmp;
	}

	if(arg->valueType == VALUE_TRACER){
		switch (op->as.binop.op) {
			case OP_PLUS: return *arg; // No need to do anything, +x is just x
			case OP_MINUS: return tracer_unop(e, IR_NEG, arg);
			default:
				runtime_error(e, "This operator can't be used on traced values");
				return make_nan();
		}
	}

	UnaryFn fn = unop_dispatch[op->as.binop.op][arg->valueType];

	if(!fn){
		runtime_error(e, "Unsupported operation!");
		return make_nan();
	}

	return fn(a, arg);


	runtime_error(e, "Unrecognized unary operator");
	exit(1);

}

Value eval_binop(Arena *a, Environment *e, AST *op, Value *raw_left, Value *raw_right){

	Value *left  = raw_left;
	Value *right = raw_right;

	// Resolve variables
	// TODO: Check if it begins  in quotation  marks?  For  now, assume
	//       all strings  are  variable  names
	if(left->valueType == VALUE_ID){
		*left = resolve_variable(a, e, left);
	}
	if(right->valueType == VALUE_ID){
		*right = resolve_variable(a, e, right);
	}

	if( op->as.binop.op >= OP_TYPE_LIST_COUNT ||
			left->valueType >= VALUE_TYPE_COUNT  ||
			right->valueType >= VALUE_TYPE_COUNT
			)
	{
		return make_nan();
	}

	Value tmp_l, tmp_r;
	if(op_is_arithmetic(op->as.binop.op)){
		if(left->valueType != VALUE_STRING && right->valueType != VALUE_STRING){ // Keeps printing nice
			if(left->valueType == VALUE_BOOLEAN){
				tmp_l = promote_bool_to_number(left);
				left = &tmp_l;
			}
			if(right->valueType == VALUE_BOOLEAN){
				tmp_r = promote_bool_to_number(right);
				right = &tmp_r;
			}
		}
	}

	// Check if we're dealing with tracers
	if(left->valueType == VALUE_TRACER || right->valueType == VALUE_TRACER){
		IrOp ir_op = binop_to_ir[op->as.binop.op];
		if(ir_op == IR_NONE){
			runtime_error(e, "This operator can't be used on traced values");
			return make_nan();
		}
		return tracer_binop(e, ir_op, left, right);
	}

	BinaryFn fn = binop_dispatch[op->as.binop.op][left->valueType][right->valueType];

	if(!fn){
		runtime_error(e, "Unsupported binary operation!");
		return make_nan();
	}

	return fn(a, e, left, right);

	runtime_error(e, "Expected 2 numbers, got something else!");
	exit(1);

}


Environment *push_env(Environment *e){
  Arena *fa = e->frame;

	Environment *new_env = arena_alloc(fa, sizeof(Environment));

  new_env->persistent    = e->persistent;
	new_env->parent        = env_root(e);
  new_env->frame         = e->frame;
  new_env->num_vars      = 0;
  new_env->scope_start   = 0;
  new_env->vars          = arena_alloc(fa, ENV_INITIAL_VARS * sizeof(Variable));
  new_env->vars_capacity = ENV_INITIAL_VARS;
	new_env->run_stats     = e->run_stats;
	new_env->exe_path      = e->exe_path;

	return new_env;
}

bool name_in_list(const char *name, const char *const *list){
	if(list == NULL || name == NULL) return false;
	for(size_t i = 0; list[i] != NULL; i++){
		if((strcmp(name, list[i])) == 0) return true;
	}
	return false;
}


Value call_function(Arena *ta, Environment *e, char *script_path, const char *name,
										Value *fun, size_t argc, Value *args, size_t kwargc,
										KwArg *kwargs, int *silent){
	// Sanity checks

	if (fun->valueType != VALUE_FUNCTION) {
		runtime_error(e, "%s is not a function", name);
		return make_nan();
	}

  if(fun->value.fun.kind == FN_NATIVE){

		const char *const *accepted = fun->value.fun.native_data.native->kwargs;
		for(size_t i = 0; i < kwargc; i++){
			KwArg kwarg = kwargs[i];
			if(accepted == NULL || !name_in_list(kwarg.name, accepted)){
				runtime_error(e, "%s does not take parameter '%s'", name, kwarg.name);
				return make_nan();
			}
			for(size_t j = 0; j < i; j++){
				if(strcmp(kwarg.name, kwargs[j].name) == 0){
					runtime_error(e, "%s got parameter '%s' twice", name, kwarg.name);
					return make_nan();
				}
			}
		}


    size_t argc_min = fun->value.fun.native_data.argc_min;
    size_t argc_max = fun->value.fun.native_data.argc_max;
		if((size_t)argc < argc_min || (size_t)argc > argc_max){
			if(argc_max == ARGS_VARIADIC){
				runtime_error(e, "%s expects at least %zu arguments, got %zu", name, argc_min, argc);
			}else if(argc_min == argc_max){
				runtime_error(e, "%s expects %zu arguments, got %zu", name, argc_min, argc);
			}else{
				runtime_error(e, "%s expects between %zu and %zu arguments, got %zu", name, argc_min, argc_max, argc);
			}
			return make_nan();
		}

    NativeValueDispatch dispatch = fun->value.fun.native_data.native->fn;
    Value result = dispatch(ta, e, script_path, argc, args, kwargc, kwargs, silent);
    return result;

  }

	// User-defined

	size_t num_params = fun->value.fun.definition->as.fn_def.num_args;
	Value *bound = arena_alloc(ta, num_params * sizeof(Value));
	bool *filled = arena_alloc(ta, num_params * sizeof(bool));

	if((size_t)argc > num_params){
		runtime_error(e, "%s expects %zu arguments, got %zu", name, num_params, argc);
		return make_nan();
	}


	// Positional
	for(size_t i = 0; i < argc; i++){
		bound[i]  = args[i];
		filled[i] = true;
	}

	// Kwargs
	// Fist pass: fill the slots
	for(size_t i = 0; i < kwargc; i++){
		KwArg kwarg = kwargs[i];
		AST *param  = fun->value.fun.definition->as.fn_def.params;
		bool found  = false;
		for(size_t j = 0; j < num_params && param != NULL; j++, param = param->next){
			if(strcmp(kwarg.name, param->as.param.id) == 0){
				if(filled[j]){
					runtime_error(e, "%s got parameter '%s' twice", name, kwarg.name);
					return make_nan();
				}
				bound[j]  = kwarg.value;
				filled[j] = true;
				found     = true;
				break;
			}
		}
		if(!found){
			runtime_error(e, "%s does not take parameter '%s'", name, kwarg.name);
			return make_nan();
		}
	}
	// Second pass: check if all required slots have been filled
	AST *param = fun->value.fun.definition->as.fn_def.params;
	for(size_t j = 0; j < num_params && param != NULL; j++, param = param->next){
		if(!filled[j]){
      if(!param->as.param.default_value){
        runtime_error(e, "%s is missing parameter '%s'", name, param->as.param.id);
        return make_nan();
      }
		}
	}

	// Push a new environment for the function scope

  ArenaMark scratch = arena_save(e->frame);
	ArenaMark t_mark  = arena_save(ta);
	Environment *new_env = push_env(e);

	// Set its argument values to those evaluated before

  size_t errors = e->run_stats->runtime_errors;

  AST *arg_def = fun->value.fun.definition->as.fn_def.params;
  for(size_t i = 0; i < num_params; i++, arg_def = arg_def->next){ 
    Value v = filled[i]
            ? bound[i]
            : eval_expr(ta, new_env, script_path, arg_def->as.param.default_value, silent);
    Value owned = value_clone(env_storage(new_env), &v);
    env_set_variable(new_env, arg_def->as.param.id, &owned);
  }
  if(errors != e->run_stats->runtime_errors){
    arena_restore(e->frame, scratch);
    arena_restore(ta, t_mark);
    return make_nan();
  }

	Value result;
  AST *block     = fun->value.fun.definition->as.fn_def.block;
  ExecStatus out = eval_block(ta,  new_env, script_path, block, &result);

  if(out == EXEC_ERROR){
    arena_restore(e->frame, scratch);
		arena_restore(ta, t_mark);
    return make_nan();
  }

  if(out == EXEC_BREAK || out == EXEC_CONTINUE){
    runtime_error(e, "%s outside a loop", out == EXEC_BREAK ? "break" : "continue");
    arena_restore(e->frame, scratch);
    arena_restore(ta, t_mark);
    return make_nan();
  }

  Value escaped = value_clone(ta, &result);
  arena_restore(e->frame, scratch);
	Value parked  = value_clone(e->frame, &escaped);
	arena_restore(ta, t_mark);
	escaped       = value_clone(ta, &parked);
  arena_restore(e->frame, scratch);
	return escaped;
}

//============================== 
//
//    Printing
//
//============================== 

// This helper always makes sure we have enough space
// in the buffer for writing
static void out_reserve(Out *o, size_t amount){
	size_t need = o->len + amount + 1;
	if(need <= o->cap) return;
	size_t new_cap = o->cap ? o->cap : 64;
	while(new_cap < need) new_cap *= 2;
	char *new_buf = arena_alloc(o->a, new_cap);
	if(o->len) memcpy(new_buf, o->buf, o->len);
	o->buf = new_buf;
	o->cap = new_cap;
}

void out_putc(Out *o, char c){
	if(o->file) { fputc(c, o->file); return; }
	out_reserve(o, 1);
	o->buf[o->len++] = c;
	o->buf[o->len] = '\0';
}

void out_puts(Out *o, const char *s){
	if(o->file) { fputs(s, o->file); return; }
	size_t n = strlen(s);
	out_reserve(o, n);
	memcpy(o->buf + o->len, s, n);
	o->len         += n;
	o->buf[o->len]  = '\0';
}

void out_printf(Out *o, const char *fmt, ...) __attribute__((format(AKTUA_PRINTF, 2, 3)));
void out_printf(Out *o, const char *fmt, ...) {
	va_list args;
	va_start(args, fmt);
	
	if(o->file){
		vfprintf(o->file, fmt, args);
		va_end(args);
		return;
	}

	// The well-known measure-then-write pattern:
	// first we measure
	va_list copy;
	va_copy(copy, args);
	int n = vsnprintf(NULL, 0, fmt, copy);
	va_end(copy);

	// Then we write
	if(n > 0) {
		out_reserve(o, (size_t)n);
		vsnprintf(o->buf + o->len, (size_t)n + 1, fmt, args);
		o->len += (size_t)n;
	}
	va_end(args);
}


int format_complex(char *buf, size_t n, double complex z, int sig, bool compact){
  char re_buf[32], im_buf[32];
  double im = cimag(z);
  format_number(re_buf, sizeof(re_buf), creal(z), sig);
  format_number(im_buf, sizeof(im_buf), fabs(im), sig);
  const char *sep = compact ? (im < 0 ? "-" : "+") : (im < 0 ? " - " : " + ");
  return snprintf(buf, n, "%s%s%si", re_buf, sep, im_buf);
}       

int format_tensor_element(char *buf, size_t n, const Tensor *t, size_t off){
  if(t->dtype == DTYPE_REAL) return format_number(buf, n, t->data.re[off], DISPLAY_SIG);
  return format_complex(buf, n, t->data.cx[off], DISPLAY_SIG, true);
}

int tensor_max_width(Tensor *t){
  size_t idx[MAX_DIMS];
  char   buf[80];
  int    width = 0;
  for(size_t p = 0; p < t->count; p++){ 
    tensor_unravel_index(t, idx, p);
    int len = format_tensor_element(buf, sizeof(buf), t, tensor_get_offset(t, idx));
    if(len > width) width = len;
  }
  return width;
}

void write_tensor_element(Out *out, const Tensor *t, size_t off, int width){
  char buf[80];
  format_tensor_element(buf, sizeof(buf), t, off);
  out_printf(out, "%*s", width, buf);
}

void write_tensor_rec(Out *out, Tensor *t, size_t dim, size_t offset, int width, int indent){
  out_putc(out, '[');
  for(size_t i = 0; i < t->sizes[dim]; i++){
    size_t off = offset + i * t->strides[dim];
    if(dim == t->ndim - 1) write_tensor_element(out, t, off, width);
    else                   write_tensor_rec(out, t, dim + 1, off, width, indent);

    if(i + 1 == t->sizes[dim]) continue;                       // nothing after the last 
    if(dim == t->ndim - 1){ out_puts(out, ", "); continue; }      // between numbers in a row

    out_putc(out, ',');
    for(size_t k = 0; k < t->ndim - dim - 1; k++) out_putc(out, '\n');  // newline, plus a 
    out_printf(out, "%*s", indent + (int)dim + 1, "");               // line up under the 
  }
  out_putc(out, ']');
}
          
void write_tensor(Out *out, Tensor *t, int indent){
  write_tensor_rec(out, t, 0, 0, tensor_max_width(t), indent);
}

bool is_scalar(Value *v){
	if(
			v->valueType == VALUE_TENSOR            ||
			v->valueType == VALUE_TUPLE             ||
			v->valueType == VALUE_POLYNOMIAL        ||
			v->valueType == VALUE_TRANSFER_FUNCTION
		) return false;
	return true;
}

static void write_indented(Out *out, const char *s, int indent){
	for(; *s != '\0'; s++){
		out_putc(out, *s);
		if(*s == '\n') out_printf(out, "%*s", indent, "");
	}
}


static bool tuple_fits_inline(Tuple *t){
	for(size_t i = 0; i < t->size; i++){
		Value *item = &t->items[i];
		if(item->valueType == VALUE_TUPLE){
			if(!tuple_fits_inline(&item->value.tuple)) return false;
		}else if(!is_scalar(item)){
			return false;
		}
	}
	return true;
}

// Short tuples go on one line, like the input syntax: (1, "a", true)
// Anything holding a tensor, polynomial or transfer function goes one item per line:
// (
//   [1, 2, 3],
//   [4, 5, 6],
// )
static void write_tuple(Out *out, Arena *ta, Environment *e, Tuple *t, int indent){
	if(tuple_fits_inline(t)){
		out_putc(out, '(');
		for(size_t i = 0; i < t->size; i++){
			write_value(out, ta, e, &t->items[i], indent, true);
			if(i + 1 < t->size) out_puts(out, ", ");
		}
		out_putc(out, ')');
		return;
	}

	out_puts(out, "(\n");
	for(size_t i = 0; i < t->size; i++){
		out_printf(out, "%*s", indent + 2, "");
		write_value(out, ta, e, &t->items[i], indent + 2, true);
		out_puts(out, ",\n");
	}
	out_printf(out, "%*s)", indent, "");
}

static void write_value(Out *out, Arena *ta, Environment *e, Value *value, int indent, bool quote_strings){
	switch(value->valueType){
		case VALUE_ID:
			{
				Value resolved = resolve_variable(ta, e, value);
				if(resolved.valueType == VALUE_NAN){
					out_puts(out, value->value.id);
				}else{
					write_value(out, ta, e, &resolved, indent, quote_strings);
				}
				break;
			}
		case VALUE_NAN:
			{
				out_puts(out, "nan");
				break;
			}
		case VALUE_NUMBER:
			{
        char buf[32];
        format_number(buf, 32, value->value.number, DISPLAY_SIG);
				out_puts(out, buf);
				break;
			}
		case VALUE_BOOLEAN:
			{
				out_puts(out, value->value.boolean ? "true" : "false");
				break;
			}
		case VALUE_COMPLEX: 
      {
        double complex z = value->value.complex_number;
        char buf[80];
        if(fabs(cimag(z)) > 1e-12 * MAX(1.0, fabs(creal(z)))) format_complex(buf, sizeof(buf), z,
            DISPLAY_SIG, false);
        else                                                  format_number(buf, sizeof(buf),
            creal(z), DISPLAY_SIG);
        out_puts(out, buf);
        break;
      }
		case VALUE_STRING:
			{
        if(quote_strings) out_printf(out, "\"%s\"", value->value.str);
        else              out_puts(out, value->value.str);
				break;
			}
		case VALUE_TENSOR:
			{
        write_tensor(out, &value->value.tensor, indent);
				break;
			}
		case VALUE_TUPLE:
			{
        write_tuple(out, ta, e, &value->value.tuple, indent);
				break;
			}
		case VALUE_POLYNOMIAL:
			{
        char buf[1024];
        poly_repr(ta, &value->value.poly, buf, "x");
        write_indented(out, buf, indent);
				break;
			}
		case VALUE_FUNCTION:
			{
        char buf[1024];
        if(value->value.fun.kind == FN_NATIVE){
          function_repr(
              ta, 
              value->value.fun.native_data.argc_min,
              value->value.fun.native_data.argc_max,
							value->value.fun.native_data.native->name,
              buf
          );
        }else{
          function_repr(
              ta, 
              value->value.fun.definition->as.fn_def.num_args,
              value->value.fun.definition->as.fn_def.num_args,
              value->value.fun.definition->as.fn_def.id,
              buf
          );
        }
        out_printf(out, "%s%s", value->value.fun.kind == FN_NATIVE ? "native " : "", buf);
				break;
			}
		case VALUE_TRANSFER_FUNCTION:
			{
        char buf[1024];
        transfer_function_repr(ta, &value->value.tf, buf, sizeof(buf));
        write_indented(out, buf, indent);
				break;
			}
		default:
			{
				break;
			}
	}
}

// Prints a single value followed by one newline, without the blank lines
// that print_value puts around top-level results.
static void print_value_bare(Arena *ta, Environment *e, Value *value){
	Out out = { .file = stdout };
	write_value(&out, ta, e, value, 0, false);
	putchar('\n');
}

// Top-level printing (print() and REPL results): the value surrounded by
// blank lines
void print_value(Arena *ta, Environment *e, Value *value){
  printf("\n");
  print_value_bare(ta, e, value);
  printf("\n");
}

int run_program(Arena *ta, Environment *e, FILE *f, char *script_path);

const char *last_sep(const char *file){
	size_t pos = strlen(file);
	while(pos > 0 && !is_path_sep(file[--pos])){}
	return is_path_sep(file[pos]) ? file + pos : NULL;
}

char *path_join_dir(Arena *a, const char *file, const char *rel){
	// Example:
	// a/b/script.akt + x.akt -> a/b/x.akt
	// script.tx -> current directory

	const char *last_slash = file ? last_sep(file) : NULL;
	size_t dir_len         = last_slash ? (size_t)(last_slash - file) : 1;
	const char *dir        = last_slash ? file : ".";

	size_t len = dir_len + 1 + strlen(rel);
	char *out  = arena_alloc(a, len + 1);
	snprintf(out, len + 1, "%.*s/%s", (int)dir_len, dir, rel);
	return out;

}

char *resolve_path(Arena *a, char *script_path, char *exe_path, char *path){
  char *candidate = NULL;

  // base.akt            -> executable_path/libs/base.akt
  // ./folder/script.akt -> caller_path/folder/script.akt
  // Absolute paths are kept

	// Absolute
  if(is_path_absolute(path)){ return clone_string(a, path); }

  if(path[0] == '~' && is_path_sep(path[1])){
		const char *home = platform_home_dir();
    if(!home) return NULL;

    // Example:
    // path     = ~/scripts/a.akt              (15 chars)
    // home     = /home/user                   (10 chars)
    // combined = /home/user/scripts/a.akt     (24 chars) -> len1 + len2 - 1

    size_t len       = strlen(home) + strlen(path) - 1;
    candidate        = arena_alloc(a, len + 1);
    sprintf(candidate, "%s%s", home, path + 1);
    candidate[len]   = '\0';
    return candidate;
  }

	if(
			strncmp(path, "./", 2)  == 0 ||
			strncmp(path, "../", 3) == 0
		){ return path_join_dir(a, script_path, path); }

	char *lib = path_join_dir(a, exe_path, "libs/x"); // Placeholder so that we can reuse this fn
	lib[strlen(lib) - 1] = '\0';
	return path_join_dir(a, lib, path);
}

int import_script(Arena *ta, Environment *e, char *importer, char *path){ 
  char *resolved_path = resolve_path(ta, importer, e->exe_path, path);
  FILE *f             = fopen(resolved_path, "r");
  if(f == NULL){
    perror(path);
    return 1;
  }
  int code = run_program(ta, e, f, resolved_path);
  fclose(f);
  return code;
}


Value unary_callable_poly_num(Arena *a, Environment *e, Value *caller, Value *arg){
  return make_num(poly_horner(caller->value.poly, arg->value.number));
}
Value unary_callable_poly_complex(Arena *a, Environment *e, Value *caller, Value *arg){
	double complex x = as_complex(arg);
  return make_complex(poly_horner_cx(caller->value.poly, x));
}
Value unary_callable_poly_tensor(Arena *a, Environment *e, Value *caller, Value *arg){
	Tensor t    = arg->value.tensor;
	DType dtype = t.dtype;
	
	Tensor tout;
	if(tensor_init_like(a, &tout, &t, t.dtype) != 0){
		runtime_error(e, "Failed to initialize tensor");
		return make_nan();
	}

	for(size_t i = 0; i < tout.count; i++){
		if(dtype == DTYPE_REAL){
			tout.data.re[i] = poly_horner(caller->value.poly, t.data.re[i]);
		}else{
			tout.data.cx[i] = poly_horner_cx(caller->value.poly, t.data.cx[i]);
		}
	}

	return make_tensor(tout);
}

Value unary_callable_tf_num(Arena *a, Environment *e, Value *caller, Value *arg){
  double num_val = poly_horner(caller->value.tf.num, arg->value.number);
  double den_val = poly_horner(caller->value.tf.den, arg->value.number);
  return make_num(num_val/den_val);
}

Value unary_callable_tf_complex(Arena *a, Environment *e, Value *caller, Value *arg){
	double complex x = as_complex(arg);
  double complex num_val = poly_horner_cx(caller->value.tf.num, x);
  double complex den_val = poly_horner_cx(caller->value.tf.den, x);
  return make_complex(num_val/den_val);
}

Value unary_callable_tf_tensor(Arena *a, Environment *e, Value *caller, Value *arg){
	Tensor t    = arg->value.tensor;
	DType dtype = t.dtype;
	
	Tensor tout;
	if(tensor_init_like(a, &tout, &t, t.dtype) != 0){
		runtime_error(e, "Failed to initialize tensor");
		return  make_nan();
	}

	for(size_t i = 0; i < tout.count; i++){
		if(dtype == DTYPE_REAL){
			double x           = t.data.re[i];
			double num         = poly_horner(caller->value.tf.num, x);
			double den         = poly_horner(caller->value.tf.den, x);
			tout.data.re[i]    = num / den;
		} else {
			double complex x   = t.data.cx[i];
			double complex num = poly_horner_cx(caller->value.tf.num, x);
			double complex den = poly_horner_cx(caller->value.tf.den, x);
			tout.data.cx[i]    = num / den;
		}
	}

	return make_tensor(tout);
}

UnaryValueDispatch callable_values_dispatch[VALUE_TYPE_COUNT][VALUE_TYPE_COUNT] = {
  [VALUE_POLYNOMIAL] = {
    [VALUE_NUMBER]  = unary_callable_poly_num,
    [VALUE_COMPLEX] = unary_callable_poly_complex,
    [VALUE_TENSOR]  = unary_callable_poly_tensor,
  },
  [VALUE_TRANSFER_FUNCTION] = {
    [VALUE_NUMBER]  = unary_callable_tf_num,
    [VALUE_COMPLEX] = unary_callable_tf_complex,
    [VALUE_TENSOR]  = unary_callable_tf_tensor,
  },
};



void register_natives(Environment *e, const NativeFn *fns, size_t count){
  for(size_t i = 0; i < count; i++){
    NativeFunctionData data = {
      .argc_min = fns[i].argc_min,
      .argc_max = fns[i].argc_max,
			.native   = &fns[i]
    };
    Function native_fn = {
      .kind        = FN_NATIVE,
      .native_data = data
    };
    Value fn = make_function(native_fn);
    env_set_variable(e, fns[i].name, &fn);
  }
}

void initialize_native_fns(Environment *e){
	register_natives(e, natives, LEN(natives));
}

static const NativeModule *native_modules[] = {
	&hydraulics_module,
	&orbital_module,
	&ode_module,
};

int import_native_module(Environment *e, const char *name){
	for(size_t i = 0; i < LEN(native_modules); i++){
		if(strcmp(name, native_modules[i]->name) == 0){
			register_natives(e, native_modules[i]->fns, native_modules[i]->count);
			return 1;
		}
	}
	return 0;
}

Value eval_postfix(Arena *ta, Environment *e, char *script_path, AST *postfix, int *silent){
	AST *target = postfix->as.postfix_op.target;
	char *name  = postfix->as.postfix_op.op;

	Value val = eval_expr(ta, e, script_path, target, silent);
	if(val.valueType == VALUE_NAN) return val;

	for(size_t i = 0; i < LEN(postfix_fn_list); i++){
		if(strcmp(name, postfix_fn_list[i].name) == 0){
			Value out = postfix_fn_list[i].fn(ta, e, &val);
			return out;
		}
	}

	runtime_error(e, "Undefined postfix operator %s", name);
	return make_nan();
}

Value call_value(
		Arena *ta,
		Environment *e,
		char *script_path,
		const char *name,
		Value *callee,
		size_t argc,
		Value *args,
		size_t kwargc,
		KwArg *kwargs,
    int *silent
		)
{
	if(callee->valueType == VALUE_FUNCTION) 
		return call_function(ta, e, script_path, name, callee, argc, args, kwargc, kwargs, silent);

	if(kwargc > 0){
		runtime_error(e, "Only functions can take keyword arguments");
		return make_nan();
	}

	if(argc != 1){
		runtime_error(e, "%s takes one argument, got %zu", name, argc);
		return make_nan();
	}

	if(callee->valueType >= VALUE_TYPE_COUNT ||
			args[0].valueType >= VALUE_TYPE_COUNT)
	{
		runtime_error(e, "Unsupported operation!");
		return make_nan();
	}

	UnaryValueDispatch dispatch = 
		callable_values_dispatch[callee->valueType][args[0].valueType];


	if(!dispatch){
		runtime_error(e, "%s can't be called with that argument", name);
		return make_nan();
	}

	return dispatch(ta, e, callee, &args[0]);
}

KwArg *eval_kwargs(Arena *ta, Environment *e, char *script_path, AST *first_arg, size_t argc, size_t kwargc, int *silent) {
	if(kwargc == 0) return NULL;
	KwArg *kwargs = arena_alloc(ta, kwargc * sizeof(KwArg));

	AST *arg = first_arg;
	for(size_t j = 0; j < argc && arg != NULL; j++) arg = arg->next; // skips positionals
	for(size_t i = 0; i < kwargc && arg != NULL; i++, arg = arg->next){
		kwargs[i].name  = arg->as.call_arg.name;
		kwargs[i].value = eval_expr(ta, e, script_path, arg->as.call_arg.value, silent);
	}
	return kwargs;
}

Value *eval_args(Arena *ta, Environment *e, char *script_path, AST *first_arg, size_t argc, int *silent) {
	Value *args = arena_alloc(ta, argc * sizeof(Value));
	size_t i = 0;
	for(AST *arg = first_arg; arg != NULL && i < argc; arg = arg->next){
		args[i++] = eval_expr(ta, e, script_path, arg, silent);
	}
	return args;
}


Value eval_call(Arena *ta, Environment *e, char *script_path, AST *call, int *silent){
	size_t errors = e->run_stats->runtime_errors;
	Value  callee = eval_expr(ta, e, script_path, call->as.call.callee, silent);
	size_t argc   = call->as.call.num_arguments;
	size_t kwargc = call->as.call.num_kwargs;
	Value *args   = eval_args(ta, e, script_path, call->as.call.first_arg, argc, silent);
	KwArg *kwargs = eval_kwargs(ta, e, script_path, call->as.call.first_arg, argc, kwargc, silent);
	if(errors != e->run_stats->runtime_errors){
		*silent = 1;
		return make_nan();
	}
	return call_value(ta, e, script_path, "expression", &callee, argc, args, kwargc, kwargs, silent);
}

Value eval_func_call(Arena *ta, Environment *e, char *script_path, AST *fn, int *silent){
	size_t errors = e->run_stats->runtime_errors;
  char *name  = fn->as.fn_call.fn_name;
  size_t argc = fn->as.fn_call.num_arguments;
	Value *args = eval_args(ta, e, script_path, fn->as.fn_call.first_arg, argc, silent);
  size_t kwargc = fn->as.fn_call.num_kwargs;
	KwArg *kwargs = eval_kwargs(ta, e, script_path, fn->as.fn_call.first_arg, argc, kwargc, silent);
	if(errors != e->run_stats->runtime_errors){
		*silent = 1;
		return make_nan();
	}
	Variable *var = env_find_variable(e, name);
	if(!var){
		runtime_error(e, "Undefined function %s", name);
		return make_nan();
	}
	return call_value(ta, e, script_path, name, var->value, argc, args, kwargc, kwargs, silent);
}

// Resolves one index against a dimension of the given size; negatives count from the end
static bool resolve_index(Environment *e, const char *name, Value v, size_t axis, size_t size, size_t *out){
	if(v.valueType != VALUE_NUMBER){
		runtime_error(e, "%s: index on axis %zu must be a number", name, axis);
		return false;
	}
	double raw = v.value.number;
	if(raw != floor(raw)){
		runtime_error(e, "%s: indices must be integers (given %g)", name, raw);
		return false;
	}
  if(size == 0){ runtime_error(e, "%s: axis %zu is empty", name, axis); return false; }
	if(raw < -(double)size || raw >= (double)size){
		runtime_error(e, "%s: index %g out of range for axis %zu of size %zu (valid: %g to %zu)",
				name, raw, axis, size, -(double)size, size - 1);
		return false;
	}
	*out = (size_t)(raw < 0 ? raw + (double)size : raw);
	return true;
}

typedef struct {
	size_t start;
	size_t len;
	bool   keep; // Whether we keep the axis. Slices keep it, integers drop it
} AxisRange;

static bool resolve_slice(Arena *ta, Environment *e, char *script_path, int *silent,
													const char *name, AST *slice, size_t axis, size_t size,
													AxisRange *out)
{
	double raw_start = 0;
	if(slice->as.slice.start){
		Value v = eval_expr(ta, e, script_path, slice->as.slice.start, silent);
		if(v.valueType != VALUE_NUMBER) { 
			runtime_error(e, "%s: slice indices must be numbers", name);
			return false;
		}
		if(v.value.number != round(v.value.number)){
			runtime_error(e, "%s: slice indices must be integers", name);
			return false;
		}
		raw_start = v.value.number;
		if(v.value.number < 0) raw_start += size;
	}

	double raw_stop = size;
	if(slice->as.slice.stop){
		Value v = eval_expr(ta, e, script_path, slice->as.slice.stop, silent);
		if(v.valueType != VALUE_NUMBER) { 
			runtime_error(e, "%s: slice indices must be numbers", name);
			return false;
		}
		if(v.value.number != round(v.value.number)){
			runtime_error(e, "%s: slice indices must be integers", name);
			return false;
		}
		raw_stop = v.value.number;
		if(raw_stop < 0) raw_stop += size;
	}
	if(!(0 <= raw_start && raw_start <= raw_stop && raw_stop <= size)){
		runtime_error(e, "%s: indices out of order: expected 0 <= %g <= %g <= %zu", name, raw_start, raw_stop, size);
		return false;
	}
	size_t start = (size_t) raw_start;
	size_t stop  = (size_t) raw_stop;
	*out = (AxisRange) {start, stop - start, true};
	return true;
}

Value eval_indexing(Arena *ta, Environment *e, char *script_path, AST *indexing, int *silent){

  AST *target        = indexing->as.indexing.target;
  const char *name   = target->type == AST_ID ? target->as.literal.value.id : "expression";

	size_t errors      = e->run_stats->runtime_errors;
	Value target_value = eval_expr(ta, e, script_path, target, silent);
	if(e->run_stats->runtime_errors != errors) return make_nan();

	if(target_value.valueType == VALUE_TUPLE){
		AST *node = indexing->as.indexing.first;
		if(node->next != NULL){
			runtime_error(e, "Tuples take a single index: %s", name);
			return make_nan();
		}
		Value v = eval_expr(ta, e, script_path, node, silent);
		if(e->run_stats->runtime_errors != errors) return make_nan();
		size_t i;
		if(!resolve_index(e, name, v, 0, target_value.value.tuple.size, &i)) return make_nan();
		return target_value.value.tuple.items[i];
	}

	if(target_value.valueType != VALUE_TENSOR) { 
		runtime_error(e, "Can't index from variable %s", name);
		return make_nan();
	}


	AxisRange ar[MAX_DIMS];
	size_t k  = 0;
	Tensor *t = &target_value.value.tensor;
	for(AST *node = indexing->as.indexing.first; node != NULL; node = node->next, k++){
		if(k == t->ndim){
			runtime_error(e, "Too many indices");
			return make_nan();
		}

		if(node->type == AST_SLICE){
			if(!resolve_slice(ta, e, script_path, silent, name, node, k, t->sizes[k], &ar[k])) return make_nan();
		}else{
			Value v = eval_expr(ta, e, script_path, node, silent);
			if(e->run_stats->runtime_errors != errors) return make_nan();
			size_t i;
			if(!resolve_index(e, name, v, k, t->sizes[k], &i)) return make_nan();
			ar[k] = (AxisRange) { i, 1, false};
		}
		if(e->run_stats->runtime_errors != errors) return make_nan();
	}

	// This is for supporting shortcuts like: M[1] = M[1,:,:,:]
	for(; k < t->ndim; k++) ar[k] = (AxisRange){ 0, t->sizes[k], true };
	size_t out_sizes[MAX_DIMS];
	size_t out_ndim = 0;
	for(size_t j = 0; j < t->ndim; j++) if(ar[j].keep) out_sizes[out_ndim++] = ar[j].len;

	if(out_ndim == 0) { // Every index was an integer (no slices)
		size_t off = 0;
		for(size_t j = 0; j < t->ndim; j++) off += ar[j].start * t->strides[j];
		if(t->dtype == DTYPE_COMPLEX) return make_complex(t->data.cx[off]);
		return make_num(t->data.re[off]);
	}

	// Gathering the output tensor
	Tensor out;
	if(tensor_init(ta, &out, out_ndim, out_sizes, t->dtype) != 0) return make_nan();

	size_t out_idx[MAX_DIMS];
	size_t src[MAX_DIMS];
	for(size_t j = 0; j < out.count; j++){
		// Which output element is this?
		tensor_unravel_index(&out, out_idx, j);

		// Where did it come from? Dropped axes stay at start,
		// kept axes advance with the next output coordinate
		size_t p = 0;
		for(size_t d = 0; d < t->ndim; d++)
			src[d] = ar[d].start + (ar[d].keep ? out_idx[p++] : 0);

		size_t to   = tensor_get_offset(&out, out_idx);
		size_t from = tensor_get_offset(t, src);
		if(t->dtype == DTYPE_COMPLEX) out.data.cx[to] = t->data.cx[from];
		else                          out.data.re[to] = t->data.re[from];
	}
	return make_tensor(out);
}

Value eval_array(Arena *ta, Environment *e, char *script_path, AST *array, int *silent){
	size_t num_rows = 0;
	for(AST *row = array->as.array.first; row != NULL; row = row->next) num_rows++;

	if(num_rows == 0){
		// Empty literal []: a 1-D tensor with no elements
		size_t sizes[MAX_DIMS] = {0};
		Tensor t;
		if(tensor_init(ta, &t, 1, sizes, DTYPE_REAL) != 0) return make_nan();
		return make_tensor(t);
	}

	DType dtype    = DTYPE_REAL;

	if(num_rows == 1){
		// This is a vector
		size_t num_els = 0;
		AST *row       = array->as.array.first;
		for(AST *expr  = row->as.row.first; expr != NULL; expr = expr->next) num_els++;

		size_t sizes[MAX_DIMS] = {0};
		sizes[0]               = num_els;

		Tensor t;
		tensor_init(ta, &t, 1, sizes, dtype);

		Value *values = arena_alloc(ta, num_els * sizeof(Value));
		size_t idx = 0;
		for(AST *expr  = row->as.row.first; expr != NULL; expr = expr->next) {
			values[idx] = eval_expr(ta, e, script_path, expr, silent);
			if(values[idx].valueType != VALUE_NUMBER && values[idx].valueType != VALUE_COMPLEX){
				runtime_error(e, "Arrays can only be built of numeric values");
				return make_nan();
			}
			if(values[idx].valueType == VALUE_COMPLEX) dtype = DTYPE_COMPLEX;
			idx++;
		}
		size_t indices[MAX_DIMS] = {0};
		for(size_t i = 0; i < num_els; i++){
			indices[0] = i;
			size_t offset = tensor_get_offset(&t, indices);
			if(dtype == DTYPE_REAL) t.data.re[offset] = values[i].value.number;
			else                    t.data.cx[offset] = values[i].value.complex_number;
		}
		t.dtype = dtype;

		return make_tensor(t);
	}

	// This is a matrix
	// Important: we assume that the number of columns is given by the number
	// of elements in the first row

	size_t num_cols = 0;
	AST *first_row  = array->as.array.first;
	for(AST *expr   = first_row->as.row.first; expr != NULL; expr = expr->next) num_cols++;

	size_t sizes[MAX_DIMS] = {0};
	sizes[0]               = num_rows;
	sizes[1]               = num_cols;

	Tensor t;
	tensor_init(ta, &t, 2, sizes, dtype);

	Value *values = arena_alloc(ta, t.count * sizeof(Value));

	size_t i = 0;
	size_t j = 0;
	size_t indices[MAX_DIMS] = {0};
	for(AST *row = array->as.array.first; row != NULL; row = row->next){
		j = 0;
		for(AST *expr = row->as.row.first; expr != NULL; expr = expr->next){
			indices[0] = i;
			indices[1] = j;
			size_t idx = tensor_get_offset(&t, indices);
			values[idx] = eval_expr(ta, e, script_path, expr, silent);
			if(values[idx].valueType != VALUE_NUMBER && values[idx].valueType != VALUE_COMPLEX){
				runtime_error(e, "Arrays can only be built of numeric values");
				return make_nan();
			}
			if(values[idx].valueType == VALUE_COMPLEX) dtype = DTYPE_COMPLEX;
			j++;
		}
		i++;
	}

	for(size_t idx = 0; idx < t.count; idx++){
		tensor_unravel_index(&t, indices, idx);
		if(dtype == DTYPE_REAL) t.data.re[idx] = values[idx].value.number;
		else                    t.data.cx[idx] = values[idx].value.complex_number;
	}
	t.dtype = dtype;

	return make_tensor(t);
}


Value eval_expr(Arena *ta, Environment *e, char *script_path, AST *expr, int *silent){
	Value value = {0};

	switch(expr->type){
		case AST_ID:
			{
				value = resolve_variable(ta, e, &expr->as.literal);
				break;
			}
		case AST_LITERAL:
			{

				Value literal = expr->as.literal;
				if(literal.valueType == VALUE_STRING){
					literal = resolve_variable(ta, e, &expr->as.literal);
				}
				value = literal;
				break;
			}
		case AST_ARRAY:
			{
				value = eval_array(ta, e, script_path, expr, silent);
				break;
			}
		case AST_TUPLE:
			{
				value.valueType        = VALUE_TUPLE;
				value.value.tuple.size = expr->as.tuple.size;
				value.value.tuple.items = arena_alloc(ta, expr->as.tuple.size * sizeof(Value));
        size_t i = 0;
        for(AST *item = expr->as.tuple.first; item != NULL; item = item->next){
					Value item_value = eval_expr(ta, e, script_path, item, silent);
					value.value.tuple.items[i] = item_value;
          i++;
        }
				break;
			}
		case AST_BINARY_OP:
			{
				Value left  = eval_expr(ta,  e, script_path, expr->as.binop.left, silent);
				Value right = eval_expr(ta,  e, script_path, expr->as.binop.right, silent);
				value       = eval_binop(ta, e, expr, &left, &right);
				break;
			}
		case AST_UNARY_OP:
			{
				Value arg = eval_expr(ta,  e, script_path, expr->as.unop.arg, silent);
				value     = eval_unop(ta, e, expr, &arg);
				break;
			}
		case AST_FN_CALL:
			{
				value = eval_func_call(ta, e, script_path, expr, silent);
				break;
			}
		case AST_CALL:
			{
				value = eval_call(ta, e, script_path, expr, silent);
				break;
			}
		case AST_POSTFIX_OP:
			{
				value = eval_postfix(ta, e, script_path, expr, silent);
				break;
			}
		case AST_INDEXING:
			{
				value = eval_indexing(ta, e, script_path, expr, silent);
				break;
			}
		default:
			{
				fprintf(stderr, "Unreachable [eval_expr]\n");
				exit(1);
			}
	}

	return value;
}

ExecStatus eval_block(
    Arena *ta,
    Environment *e,
    char *script_path,
    AST *block,
    Value *result_out
) {
    Value result = make_num(0);

    // Variables declared in this block end with it. They are always the last
    // ones in e->vars, so forgetting them is just restoring the count. Values
    // are copied out, and their storage is untouched, so results stay valid.
    size_t mark        = e->num_vars;
    size_t outer_scope = e->scope_start;
    e->scope_start     = mark;

		size_t errors = e->run_stats->runtime_errors;
		for (AST *stmt = block->as.statement_list.first; stmt != NULL; stmt = stmt->next) {
			if (stmt->statement_type == STATEMENT_EXPR) {
				int silent = 1;
				result = eval_expr( ta, e, script_path, stmt, &silent);
			} else {
				int err = eval_stmt(ta, e, script_path, stmt, result_out);
				if (err != 0) {
					e->num_vars    = mark;
          e->scope_start = outer_scope;
					return err;
				}

				result = make_num(0);
			}
			if(e->run_stats->runtime_errors != errors){
				e->num_vars    = mark;
        e->scope_start = outer_scope;
				return EXEC_ERROR;
			}
		}

    if (result_out)
        *result_out = result;

    e->num_vars    = mark;
    e->scope_start = outer_scope;
    return 0;
}

int eval_tensor_assignment(Arena *ta, Environment *e, char *script_path, AST *stmt, int *silent){
	char *dst = stmt->as.statement.dst;
	Variable *tensor = NULL;
	if((tensor = env_find_local(e, dst)) == NULL){
		runtime_error(e, "Variable %s has not been defined", dst);
		return 1;
	}
	if(tensor->value->valueType != VALUE_TENSOR){
		runtime_error(e, "Expected %s to be a tensor", dst);
		return 1;
	}
	size_t offset      = 0;
	size_t index_count = 0;
	size_t count       = tensor->value->value.tensor.count;
	size_t ndim        = tensor->value->value.tensor.ndim;
	size_t *strides    = tensor->value->value.tensor.strides;
	size_t *sizes      = tensor->value->value.tensor.sizes;
	DType dtype        = tensor->value->value.tensor.dtype;

	ArenaMark save     = arena_save(ta);

	for(
			AST *index = stmt->as.statement.tensor_indices;
			index != NULL;
			index = index->next, index_count++
		 )
	{
		if(index_count >= ndim){
			runtime_error(e, "%s has %zu dimensions, got more indices", dst, ndim);
			return 1;
		}
		if(index->type == AST_SLICE){
			runtime_error(e, "%s: assigning to slices coming soon :)", dst);
			return 1;
		}
		Value idx_value = eval_expr(ta, e, script_path, index, silent);
		size_t i;
		if(!resolve_index(e, dst, idx_value, index_count, sizes[index_count], &i)) return 1;
		offset += strides[index_count] * i;
	}
	if(index_count != ndim){ 
		runtime_error(e, "%s has %zu dimensions, got %zu indices", dst, ndim, index_count); 
		return 1;
	}

	Value expr_value = eval_expr(ta, e, script_path, stmt->as.statement.expr, silent);
	if(expr_value.valueType != VALUE_NUMBER && expr_value.valueType != VALUE_COMPLEX){
		runtime_error(e, "Can only assign numbers to tensors.");
		return 1;
	}

	DType final_dtype     = expr_value.valueType == VALUE_COMPLEX ? DTYPE_COMPLEX : dtype;

	if(final_dtype != dtype && final_dtype == DTYPE_COMPLEX){
		double complex *new_cx = arena_alloc(env_storage(e), count * sizeof(double complex));
		for(size_t i = 0; i < count; i++) new_cx[i] = tensor->value->value.tensor.data.re[i];
		tensor->value->value.tensor.data.cx = new_cx;
	}

	if(final_dtype == DTYPE_COMPLEX){
		tensor->value->value.tensor.data.cx[offset] = 
			expr_value.valueType == VALUE_NUMBER ? 
			expr_value.value.number : 
			expr_value.value.complex_number;
	}else{
		tensor->value->value.tensor.data.re[offset] = expr_value.value.number;
	}

	tensor->value->value.tensor.dtype = final_dtype;

	arena_restore(ta, save);
	return 0;
}

int eval_variable_assignment(Arena *ta, Environment *e, char *script_path, AST *stmt, int *silent){
	char *dst = stmt->as.statement.dst;
	// Check if it has been defined before
	if(env_find_local(e, dst) == NULL){
		runtime_error(e, "Variable %s has not been defined", dst);
		return 1;
	}
	//  TODO: Check if it's not null
	SCRATCH_SCOPE(ta){
		Value value = eval_expr(ta, e, script_path, stmt->as.statement.expr, silent);
		Value saved = value_clone(env_storage(e), &value);
		env_set_variable(e, dst, &saved);
	}
	return 0;
}


ExecStatus eval_unpack(Arena *ta, Environment *e, char *script_path, AST *stmt, int *silent){
	AST *targets = stmt->as.statement.targets;
	bool declare = stmt->statement_type == STATEMENT_DECL_ASSIGN;

	// Checking if all variables exist
	if(stmt->statement_type == STATEMENT_ASSIGN){
		for(
				AST *item  = targets->as.tuple.first;
				item      != NULL;
				item       = item->next
		)
		{
			if(!env_find_local(e, item->as.literal.value.id)){
				runtime_error(e, "variable '%s' is undefined", item->as.literal.value.id);
				return EXEC_ERROR;
			}
		}
	}

	// Evaluate the expression (the rhs)
	ArenaMark scratch = arena_save(ta);
	size_t errors  = e->run_stats->runtime_errors;
	Value value    = eval_expr(ta, e, script_path, stmt->as.statement.expr, silent);
	if(e->run_stats->runtime_errors != errors){
		arena_restore(ta, scratch);
		return EXEC_ERROR;
	}
	if(value.valueType != VALUE_TUPLE){
		runtime_error(e, "can only destructure tuples");
		arena_restore(ta, scratch);
		return EXEC_ERROR;
	}
	if(value.value.tuple.size != targets->as.tuple.size){
		runtime_error(e, "tuple sizes must match: expected %zu, got %zu", 
				targets->as.tuple.size, value.value.tuple.size);
		arena_restore(ta, scratch);
		return EXEC_ERROR;
	}

	size_t i = 0;
	for(
			AST *item  = stmt->as.statement.targets->as.tuple.first;
			item      != NULL;
			item       = item->next, i++
		 )
	{
		Value saved = value_clone(env_storage(e), &value.value.tuple.items[i]);
		if(declare) env_declare_variable(e, item->as.literal.value.id, &saved) ;
		else env_set_variable(e, item->as.literal.value.id, &saved);
	}

	arena_restore(ta, scratch);
	return EXEC_OK;
}

ExecStatus eval_stmt(
		Arena* ta,
		Environment *e,
		char *script_path,
		AST *stmt,
		Value *result_out
		){
  int silent = 0;

	if(stmt->statement_type == STATEMENT_EXPR){
    SCRATCH_SCOPE(ta){
			size_t errors = e->run_stats->runtime_errors;
			Value result  = eval_expr(ta, e, script_path, stmt, &silent);
			if(!silent && e->run_stats->runtime_errors == errors) print_value(ta, e, &result);
    }
		return 0;
	}

	if(stmt->statement_type == STATEMENT_DECL_ASSIGN || stmt->statement_type == STATEMENT_ASSIGN){
		if(stmt->as.statement.targets){
			return eval_unpack(ta, e, script_path, stmt, &silent);
		}
	}

	if(stmt->statement_type == STATEMENT_DECL_ASSIGN){
		char *dst = stmt->as.statement.dst;

    SCRATCH_SCOPE(ta){
      Value value = eval_expr(ta, e, script_path, stmt->as.statement.expr, &silent);
      Value saved = value_clone(env_storage(e), &value);
      env_declare_variable(e, dst, &saved);
    }
		return 0;
	}

	if(stmt->statement_type == STATEMENT_ASSIGN){
		if(stmt->as.statement.tensor_indices != NULL)
			return eval_tensor_assignment(ta, e, script_path, stmt, &silent);
		return eval_variable_assignment(ta, e, script_path, stmt, &silent);
	}

	if(stmt->statement_type == STATEMENT_FUNCTION_DEF){
		char *id = stmt->as.fn_def.id;

		// Check if it has been defined before
		if(env_find_variable(e, id) != NULL){
			runtime_error(e, "There's already a variable with the name: %s", id);
			return 1;
		}

    Function fun = {
      .kind       = FN_USER,
      .definition = stmt
    };
    Value value   = make_function(fun);
    env_set_variable(e, id, &value);

		return 0;
	}

  if(stmt->statement_type == STATEMENT_IF){
    Value cond = eval_expr(
        ta, e, script_path,
        stmt->as.if_stmt.condition, &silent
        );

    if (cond.valueType != VALUE_NUMBER && cond.valueType != VALUE_BOOLEAN) {
			runtime_error(e,"Expected numeric or boolean condition");
      return 1;
    }

		bool cond_true = as_boolean(&cond);

    AST *branch = cond_true
      ? stmt->as.if_stmt.if_block
      : stmt->as.if_stmt.else_block;

    if (branch == NULL)
      return 0;

    if (!cond_true && stmt->as.if_stmt.else_is_elif) {
      return eval_stmt(ta, e, script_path, branch, result_out);
    }

    return eval_block(ta, e, script_path, branch, result_out);
  }

  if(stmt->statement_type == STATEMENT_FOR){

    Value iterable = eval_expr(ta, e, script_path, stmt->as.for_stmt.expr, &silent);
    if(iterable.valueType != VALUE_TENSOR || iterable.value.tensor.ndim != 1){
      runtime_error(e, "for: expected a 1-D array");
      return EXEC_ERROR;
    } 
    Tensor *it = &iterable.value.tensor;

    char *id = stmt->as.for_stmt.id->as.literal.value.id;
    for(size_t i = 0; i < it->count; i++){
      ArenaMark scratch = arena_save(ta);   // iterable lives below this mark, so it survives

      size_t off = i * it->strides[0];
      Value item = it->dtype == DTYPE_COMPLEX ? make_complex(it->data.cx[off])
                                              : make_num(it->data.re[off]);
      env_set_variable(e, id, &item);

      Value body_result;
      ExecStatus status = eval_block(ta, e, script_path, stmt->as.for_stmt.block, &body_result);
      if(status == EXEC_RETURN){
        if(result_out) *result_out = body_result;   // don't restore: it may point into ta
        return EXEC_RETURN;
      } 
      if(status == EXEC_BREAK){
        arena_restore(ta, scratch);
        return EXEC_OK;
      }
      if(status == EXEC_CONTINUE){
        arena_restore(ta, scratch);
        continue;
      }
      if(status != EXEC_OK) return status;

      arena_restore(ta, scratch);
    }   
    return EXEC_OK;
  }

	if(stmt->statement_type == STATEMENT_WHILE){
		while(1){
			ArenaMark scratch = arena_save(ta);

			Value cond = eval_expr(ta, e, script_path, stmt->as.while_stmt.expr, &silent);
			if(cond.valueType != VALUE_NUMBER && cond.valueType != VALUE_BOOLEAN){
				runtime_error(e, "while: expected a numeric or boolean condition");
				return EXEC_ERROR;
			}
			bool result = as_boolean(&cond);
			if(!result){
				arena_restore(ta, scratch);
				return EXEC_OK; 
			}       

			Value body_result;
			ExecStatus status = eval_block(ta, e, script_path, stmt->as.while_stmt.block,
					&body_result);
      if(status == EXEC_BREAK){
        arena_restore(ta, scratch);
        return EXEC_OK;
      }
      if(status == EXEC_CONTINUE){
        arena_restore(ta, scratch);
        continue;
      }
			if(status == EXEC_RETURN){
				if(result_out) *result_out = body_result;   // don't restore: it may point into ta!
					return EXEC_RETURN;
			}
			if(status != EXEC_OK) return status;

			arena_restore(ta, scratch);
		}               
	}      

  if(stmt->statement_type == STATEMENT_RETURN){
		if(!result_out) return EXEC_RETURN;
		if(!stmt->as.statement.expr){ *result_out = make_num(0); return EXEC_RETURN; }
		*result_out = eval_expr(ta, e, script_path, stmt->as.statement.expr, &silent);
		return EXEC_RETURN;
  }
  if(stmt->statement_type == STATEMENT_BREAK)    { return EXEC_BREAK; }
  if(stmt->statement_type == STATEMENT_CONTINUE) { return EXEC_CONTINUE; }

	return 0;
}

int run_ast(Arena* ta, AST *ast, Environment *e, char *script_path){

	AST *stmt = ast->as.program.statement_list->as.statement_list.first;

	while(stmt != NULL){
		size_t errors_before = e->run_stats->runtime_errors;
		ExecStatus status = eval_stmt(ta, e, script_path, stmt, NULL);
		if(e->run_stats->runtime_errors != errors_before) return EXEC_ERROR;
		if(status == EXEC_RETURN){
			printf("Return outside function body\n");
		}
    if(status == EXEC_BREAK || status == EXEC_CONTINUE){
      runtime_error(e, "%s outside a loop", status == EXEC_BREAK ? "break" : "continue");
      return EXEC_ERROR;
    }
		if(status != EXEC_OK) return status;
		stmt = stmt->next;
	}

	return 0;
}


ParseResult parse_source(
		Environment *e,  
		const char *source, 
		size_t source_len, 
		AST *ast,
		bool allow_incomplete  // <- This is only necessary for REPL mode
		)
{
	// Null-terminated

  // --------- Commands that require parsing -----------

	Token  *tokens    = arena_alloc(e->persistent, (source_len + 1) * sizeof(Token));
	if(tokens == NULL){
		fprintf(stderr, "Not enough memory to tokenize this file\n");
		return PARSE_ERROR;
	}
	size_t num_tokens = 0;
	int    err        = 0;
	err = tokenize(e->persistent, source, source_len, tokens, &num_tokens);
	if(err != 0){
		fprintf(stderr, "Tokenization error\n");
		return PARSE_ERROR;
	}

  // for(size_t i = 0; i < num_tokens; i++){
  //   token_print(&tokens[i]);
  // }

	Parser parser;
	ParseResult result = parse_tokens(e->persistent, ast, &parser, tokens, num_tokens);
	if(result == PARSE_INCOMPLETE && !allow_incomplete) result = PARSE_ERROR;
	if(result == PARSE_ERROR) report_parse_error(source, tokens, &parser);
	return result;
}

//============================== 
//
//    Helpers
//
//============================== 

size_t trim_end(char *str){
	// Ex:       this is a string      \0
	// Produces: this is a string\0
	// Assumes string to be null-terminated
	// Mutates the string in-place

	size_t size = strlen(str);
	for(int i = size - 1; i >= 0; i--){
		if(isspace(str[i])){
			str[i] = '\0';
		}else{
			break;
		}
	}

	return strlen(str);
}

//============================== 
//
//    Scope
//
//============================== 

void resolve(AST *node){
	if(node == NULL) return;
	switch(node->type){
		case AST_PROGRAM:
			{
				for(AST *current = node->as.program.statement_list;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_ID: 
			{ 
				break; 
			}
		case AST_LITERAL: { break; }
		case AST_UNARY_OP:
			{
				resolve(node->as.unop.arg);
				break;
			}
		case AST_BINARY_OP:
			{
				resolve(node->as.binop.left);
				resolve(node->as.binop.right);
				break;
			}
		case AST_POSTFIX_OP:
			{
				resolve(node->as.postfix_op.target);
				break;
			}
		case AST_ARRAY:
			{
				for(AST *current = node->as.array.first;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_INDEXING:
			{
				resolve(node->as.indexing.target);
				for(AST *current = node->as.indexing.first;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_SLICE:
			{
				
				resolve(node->as.slice.start);
				resolve(node->as.slice.stop);
				break;
			}
		case AST_TUPLE:
			{
				for(AST *current = node->as.tuple.first;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_ROW:
			{
				for(AST *current = node->as.row.first;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_STATEMENT_LIST:
			{
				for(AST *current = node->as.statement_list.first;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_CALL:
			{
				resolve(node->as.call.callee);
				for(AST *current = node->as.call.first_arg;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_FN_CALL:
			{
				for(AST *current = node->as.fn_call.first_arg;
						current != NULL;
						current = current->next){ resolve(current); }
				break;
			}
		case AST_PARAM:
			{
				resolve(node->as.param.default_value);
				break;
			}
		case AST_KWARG:
			{
				resolve(node->as.call_arg.value);
				break;
			}
		case AST_STATEMENT:
			{
				switch(node->statement_type){
					case STATEMENT_WHILE:
						{
							resolve(node->as.while_stmt.expr);
							resolve(node->as.while_stmt.block);
							break;
						}
					case STATEMENT_IF:
						{
							resolve(node->as.if_stmt.condition);
							resolve(node->as.if_stmt.if_block);
							resolve(node->as.if_stmt.else_block);
							break;
						}
					case STATEMENT_FOR:
						{
							resolve(node->as.for_stmt.expr);
							resolve(node->as.for_stmt.id);
							resolve(node->as.for_stmt.block);
							break;
						}
					case STATEMENT_EXPR: { break; } // The expression node IS the statement
					case STATEMENT_ASSIGN:
						{
							resolve(node->as.statement.expr);
							resolve(node->as.statement.targets);
							for(AST *index = node->as.statement.tensor_indices;
									index != NULL;
									index = index->next){ resolve(index); }
							break;
						}
					case STATEMENT_DECL_ASSIGN:
						{
							resolve(node->as.statement.expr);
							resolve(node->as.statement.targets);
							for(AST *index = node->as.statement.tensor_indices;
									index != NULL;
									index = index->next){ resolve(index); }
							break;
						}
					case STATEMENT_FUNCTION_DEF:
						{
							for(AST *param = node->as.fn_def.params;
									param != NULL;
									param = param->next){ resolve(param); }
							resolve(node->as.fn_def.block);
							break;
						}
					case STATEMENT_RETURN: { resolve(node->as.statement.expr); break; }
					case STATEMENT_BREAK: break;
					case STATEMENT_CONTINUE: break;
				}
				break;
			}
		case AST_NODE_TYPE_COUNT: { UNREACHABLE("resolve"); break; }
	}
}


//============================== 
//
//    Main
//
//============================== 

void print_usage(){
	printf("Usage: aktua [OPTIONS] [FILE]\n");
	printf("    Runs an Aktua script located at FILE\n");
	printf("    If a FILE argument isn't supplied, a repl is launched\n");
	printf("\n");
	printf("    -q, --quiet      Start the repl without the header\n");
	printf("    -v, --version    Show version and build info\n");
	printf("    -h, --help       Show this message\n");
	printf("        --ast FILE   Print the syntax tree of FILE without running it\n");
	printf("        --builtins   Print the builtin functions\n");
}

void cleanup(Arena *ta, Arena *a, Arena *fa, char *exe_path){
	arena_destroy(a);
	arena_destroy(ta);
	arena_destroy(fa);
	free(exe_path);
}

bool use_color(){
	return isatty(STDOUT_FILENO) && getenv("NO_COLOR") == NULL;
}

void print_repl_header(){
	if(use_color()) printf("\x1b[38;2;9;195;227mAktua\x1b[0m");
	else            printf("Aktua");
	printf(" %s - :q or Ctrl-D to quit\n", AKTUA_VERSION);
}

void print_version(){
	if(use_color()) printf("\x1b[38;2;9;195;227m");
	printf(" █████╗ ██╗  ██╗████████╗██╗   ██╗ █████╗\n");
	printf("██╔══██╗██║ ██╔╝╚══██╔══╝██║   ██║██╔══██╗\n");
	printf("███████║█████╔╝    ██║   ██║   ██║███████║\n");
	printf("██╔══██║██╔═██╗    ██║   ██║   ██║██╔══██║\n");
	printf("██║  ██║██║  ██╗   ██║   ╚██████╔╝██║  ██║\n");
	printf("╚═╝  ╚═╝╚═╝  ╚═╝   ╚═╝    ╚═════╝ ╚═╝  ╚═╝\n");
	if(use_color()) printf("\x1b[0m");
	printf("\n");
	printf("Aktua %s\n", AKTUA_VERSION);
	printf("Built %s with gcc %s\n", __DATE__, __VERSION__);
}


char *repl_read_line(const char *prompt, bool interactive){
	if(interactive) return line_read(prompt);

	// If this wasn't called from a terminal (e.g. from a pipe)
	// we revert to plain fgets calls.

	return read_line(stdin);
}


static Environment *completion_env = NULL;
void repl_complete(const char *prefix, size_t prefix_len, LineCompletions *out){
	// Keywords
	for(size_t i = 0; i < KEYWORDS_COUNT; i++){
		if(strncmp(KEYWORDS[i], prefix, prefix_len) == 0){
			line_completions_add(out, KEYWORDS[i]);
		}
	}
 // Variables
	for(Environment *env = completion_env; env != NULL; env = env->parent){
		for(size_t i = 0; i < env->num_vars; i++){
			const char *name = env->vars[i].name;
			if(strncmp(name, prefix, prefix_len) == 0){
				line_completions_add(out, name);
			}
		}
	}
}

int launch_repl(Arena *ta, Environment *e, char *script_path, bool quiet){
	bool interactive   = isatty(STDIN_FILENO); // TODO: make this portable!
  int status         = 0;
  char *buffer       = NULL; // Null-terminated

	// History file
	char history_path[1024];
	const char *home = platform_home_dir();
	bool use_history = interactive && home != NULL;
	if(use_history){
		snprintf(history_path, sizeof(history_path), "%s/.aktua_history", home);
		line_history_load(history_path);
	}
		


	size_t pending_cap = 1024;
	char *pending      = malloc(pending_cap); // This is for multi-line inputs
	size_t pending_len = 0;

	if(pending == NULL){
		fprintf(stderr, "Out of memory\n");
		return 1;
	}
	pending[0] = '\0';

	if(!quiet && isatty(STDIN_FILENO)) print_repl_header();

	if(interactive)	{
		completion_env = e;
		line_set_completion(repl_complete);
	}

  while(1){
		free(buffer);                  // free the previous line (free(NULL) does nothing)
		const char *prompt = (pending_len == 0) ? "aktua> " : "...> ";
		buffer = repl_read_line(prompt, interactive);

		if(buffer == NULL){            // End of file, or Ctrl-D
			if(pending_len == 0){
				break;
			}
			clearerr(stdin);
			pending_len = 0;
			pending[0]  = '\0';
			continue;
		}

    trim_end(buffer);

    // --------- Basic commands -----------
		if(pending_len == 0){
			if (strcmp(buffer, "") == 0)
				continue;

			if (strcmp(buffer, ":q") == 0) {
				break;
			}
		}
		if(interactive) line_history_add(buffer);

		size_t line_len = strlen(buffer);
		size_t needed = pending_len + line_len + 2; // '\n' + '\0'
		if(needed > pending_cap){
			size_t new_cap = pending_cap * 2;
			while(new_cap < needed) new_cap *= 2;
			char *grown = realloc(pending, new_cap);
			if(grown == NULL){
				fprintf(stderr, "Out of memory\n");
				status = 1;
				break;
			}
			pending     = grown;
			pending_cap = new_cap;
		}
		memcpy(pending + pending_len, buffer, line_len);
		pending_len += line_len;
		pending[pending_len++] = '\n';
		pending[pending_len]   = '\0'; 

    // Tokenization and parsing use the permanent arena
		ArenaMark scratch = arena_save(e->persistent);
    AST *ast          = arena_alloc(e->persistent, sizeof(AST));
    int result        = parse_source(e,  pending, pending_len, ast, true);
		if(result != PARSE_OK) arena_restore(e->persistent, scratch);

		if(result == PARSE_INCOMPLETE) continue;

		pending_len = 0;
		pending[0]  = '\0';

    if(result != PARSE_OK) continue;

		resolve(ast);

    // Evaluation uses temporary memory
    SCRATCH_SCOPE(ta){
      run_ast(ta, ast, e, script_path);
    }

  }
  free(buffer);
  free(pending);

	if(use_history) line_history_save(history_path);
  return status;
}

char *read_entire_file(size_t *out_len, FILE *f){
  if(fseek(f, 0, SEEK_END) != 0){
    perror("Error seeking to end of file");
    return NULL;
  }

  long file_size = ftell(f);
  if(file_size < 0){
    perror("Error telling file size");
    return NULL;
  }

  if (fseek(f, 0, SEEK_SET) != 0) {
    perror("Error seeking to start of file");
    return NULL;
  }

  char *buffer = malloc(file_size + 1);
  if(!buffer){
    perror("Memory allocation failed");
    return NULL;
  }

  size_t bytes_read = fread(buffer, 1, file_size, f);
  if (bytes_read < (size_t)file_size && ferror(f)) {
    perror("Error reading file");
    free(buffer);
    return NULL;
  }
  buffer[bytes_read] = '\0';

  if(out_len != NULL){
    *out_len = bytes_read;
  }

  return buffer;

}

void print_builtins(){
  for(size_t i = 0; i < LEN(natives); i++) printf("%s\n", natives[i].name);
}

int print_program_ast(Environment *e, FILE *f){
	size_t len         = 0;
	int parse_code     = 0;

  char *buffer = read_entire_file(&len, f);

  // Tokenization and parsing use the permanent arena
  AST *ast     = arena_alloc(e->persistent, sizeof(AST));
  parse_code   = parse_source(e,  buffer, len, ast, false);

  if(parse_code != 0){
    printf("Parsing error. Exiting with code %i...\n", parse_code);
    free(buffer);
    return parse_code;
  }

  ast_print(ast, 0);
  free(buffer);
  return parse_code;
}

int run_program(Arena *ta, Environment *e, FILE *f, char *script_path){
	size_t len         = 0;
	int parse_code     = 0;

  char *buffer = read_entire_file(&len, f);

  // Tokenization and parsing use the permanent arena
  AST *ast     = arena_alloc(e->persistent, sizeof(AST));
  parse_code   = parse_source(e,  buffer, len, ast, false);

  // ast_print(ast, 0);

	if(parse_code == 0) resolve(ast);

  // Evaluation uses temporary memory
  SCRATCH_SCOPE(ta){
    if(parse_code == 0) run_ast(ta, ast, e, script_path);
  }

  free(buffer);
  if(parse_code != 0){
    printf("Exiting with code %i...\n", parse_code);
  }
	return parse_code;
}
