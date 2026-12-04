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

// IMPORTANT: IR_NONE must be the first element of this list so that it is
// assigned an enum value of 0
#define IR_NODES_LIST   \
				X(IR_NONE)      \
				X(IR_INPUT)     \
				X(IR_CONST)     \
				X(IR_NEG)       \
				X(IR_SIN)       \
				X(IR_COS)       \
				X(IR_TANH)      \
				X(IR_EXP)       \
				X(IR_LOG)       \
				X(IR_SQR)       \
				X(IR_SQRT)      \
				X(IR_INV)       \
				X(IR_ADD)       \
				X(IR_SUB)       \
				X(IR_MUL)       \
				X(IR_DIV)       \
				X(IR_POW)       \
				X(IR_MATMUL)    \
				X(IR_SUM)       \
				X(IR_MEAN)      \
				X(IR_BROADCAST) \
				X(IR_OP_COUNT)

#define X(n) n,
typedef enum {
	IR_NODES_LIST
} IrOp;
#undef X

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
		double scalar;
		Tensor tensor;
		size_t input_index;
		int    axis;
	} attr;
} IrNode;

struct IrGraph {
	Arena *nodes_arena; // Only IR nodes
	Arena *data_arena;
	IrNode *nodes;
	size_t count;
	IrId *outputs;
	size_t num_outputs;
	uint32_t generation;
};

#endif // IR_H

