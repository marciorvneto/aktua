#ifndef IR_H
#define IR_H

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include "core.h"

//============================== 
//
//    IR
//
//============================== 

#define IR_NO_INPUT UINT32_MAX


// IMPORTANT: IR_NONE must be the first element of this list so that it is
// assigned an enum value of 0
#define IR_NODES_LIST                \
				X(IR_NONE)                   \
				Y(IR_INPUT,     "input")     \
				Y(IR_CONST,     "const")     \
				Y(IR_NEG,       "neg")       \
				Y(IR_SIN,       "sin")       \
				Y(IR_COS,       "cos")       \
				Y(IR_TANH,      "tanh")      \
				Y(IR_EXP,       "exp")       \
				Y(IR_LOG,       "log")       \
				Y(IR_SQR,       "sqr")       \
				Y(IR_SQRT,      "sqrt")      \
				Y(IR_INV,       "inv")       \
				Y(IR_ADD,       "add")       \
				Y(IR_SUB,       "sub")       \
				Y(IR_MUL,       "mul")       \
				Y(IR_DIV,       "div")       \
				Y(IR_POW,       "pow")       \
				Y(IR_MATMUL,    "matmul")    \
				Y(IR_SUM,       "sum")       \
				Y(IR_MEAN,      "mean")      \
				Y(IR_BROADCAST, "broadcast") \
				X(IR_OP_COUNT)

#define X(n) n,
#define Y(n, name) n,
typedef enum {
	IR_NODES_LIST
} IrOp;
#undef X
#undef Y

extern const char *const ir_op_names[];

typedef struct {
	size_t ndim; // Scalars have ndim = 0
	size_t sizes[MAX_DIMS];
} Shape;

typedef struct {
	IrOp op;
	DType dtype;
	Shape shape;
	IrId in[2];
	union {
		double  scalar;
		Tensor *tensor;
		size_t  input_index;
		int     axis;
	} attr;
} IrNode;

struct IrGraph {
	Arena    *data_arena;
	IrNode   *nodes;
	size_t    count;
	size_t    nodes_capacity;
	IrId     *outputs;
	size_t    num_outputs;
	uint32_t  generation;
};

Value   make_tracer(IrGraph *g, IrId id);
IrId    ir_emit(IrGraph *g, IrOp op, IrId a, IrId b, Shape shape, DType dtype);
IrGraph *ir_graph_new(Arena *persistent, size_t node_cap, size_t data_cap);
IrId    ir_const_scalar(IrGraph *g, double x);
IrId    ir_const_tensor(IrGraph *g, Tensor *t);
Value   tracer_binop(Environment *e, IrOp op, Value *l, Value *r);
Value   tracer_unop(Environment *e, IrOp op, Value *v);

#endif // IR_H

