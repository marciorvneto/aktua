#include "core.h"
#include <stddef.h>
#include <stdio.h>
#include <assert.h>
#include <string.h>
#include "ir.h"


#define X(n) #n,
#define Y(n, name) name,
const char *const ir_op_names[] = { IR_NODES_LIST };
#undef X
#undef Y
static_assert(LEN(ir_op_names) == IR_OP_COUNT + 1, "ir_op_names out of sync with IrOp");

// An IrGraph keeps its own internal arenas
IrGraph *ir_graph_new(Arena *persistent, size_t node_cap, size_t data_cap){
	IrGraph *g        = arena_alloc(persistent, sizeof(IrGraph));
	g->nodes          = arena_alloc(persistent, node_cap * sizeof(IrNode));
	g->nodes_capacity = node_cap;
	g->data_arena     = arena_alloc(persistent, sizeof(Arena));
	*g->data_arena    = (Arena){
		.base     = arena_alloc(persistent, data_cap),
		.capacity = data_cap,
	};     
	return g;
}       

IrId ir_emit(IrGraph *g, IrOp op, IrId a, IrId b, Shape shape, DType dtype){
	// Topological order (a node can only refer to existing nodes)
	assert(a == IR_NO_INPUT || a < g->count);
	assert(b == IR_NO_INPUT || b < g->count);

	if(g->count == g->nodes_capacity){
		fprintf(stderr, 
				"Traced graph exceeded its capacity of %zu nodes. Check for long loops.\n",
				g->nodes_capacity);
		exit(1);
	}

	IrId id = (IrId)g->count++;
	g->nodes[id] = (IrNode) {
		.dtype = dtype,
		.op    = op,
		.shape = shape,
		.in    = {a, b}
	};
	
	return id;
}

Value make_tracer(IrGraph *g, IrId id){
	Value v = {
		.valueType    = VALUE_TRACER,
		.value.tracer = { .graph = g, .id = id, .generation = g->generation }
	};
	return v;
}

IrId ir_const_scalar(IrGraph *g, double x){
	IrId id = ir_emit(g, IR_CONST, IR_NO_INPUT, IR_NO_INPUT, (Shape) {.ndim = 0}, DTYPE_REAL);
	g->nodes[id].attr.scalar = x;
	return id;
}

IrId ir_const_tensor(IrGraph *g, Tensor *t){
	Shape s = {.ndim = t->ndim };
	memcpy(s.sizes, t->sizes, MAX_DIMS * sizeof(size_t));

	Tensor *copy = arena_alloc(g->data_arena, sizeof(Tensor));
	*copy        = clone_tensor(g->data_arena, t);

	IrId id = ir_emit(g, IR_CONST, IR_NO_INPUT, IR_NO_INPUT, s, t->dtype);
	g->nodes[id].attr.tensor = copy;
	return id;
}

// Lifting values to tracers
static bool as_ir(Environment *e, IrGraph *g, Value *v, IrId *out){
	switch(v->valueType){
		case VALUE_TRACER:
			{
				if(
						v->value.tracer.graph != g                  ||
						v->value.tracer.generation != g->generation
					)
				{
					runtime_error(e, "A traced value escaped the compile() command that created it.");
					return false;
				}
				*out = v->value.tracer.id;
				return true;
			}
		case VALUE_NUMBER:
			{
				*out = ir_const_scalar(g, v->value.number);
				return true;
			}
		case VALUE_TENSOR:
			{
				if(v->value.tensor.dtype != DTYPE_REAL){
					runtime_error(e, "Complex tensors are currently unsupported");
					return false;
				}
				*out = ir_const_tensor(g, &v->value.tensor);
				return true;
			}
		case VALUE_BOOLEAN:
			{
				*out = ir_const_scalar(g, v->value.boolean);
				return true;
			}
		default:
			{
				runtime_error(e, "This kind of value can't be used in a traced function");
				return false;
			}
	}
}

static bool ir_broadcast_shape(Shape *x, Shape *y, Shape *out){
	return broadcast_kernel(x->ndim, y->ndim, x->sizes, y->sizes, &out->ndim, out->sizes) == 0;
}

// TODO: factor this logic out so that it matches mul_tensor_tensor?
static bool ir_matmul_shape(Shape *x, Shape *y, Shape *out){
	if(x->ndim == 0 || y->ndim == 0) return false;
	if(x->sizes[x->ndim - 1] != y->sizes[0]) return false;

	size_t nd = (x->ndim - 1) + (y->ndim - 1);
	if(nd > MAX_DIMS) return false;

	out->ndim = nd;
	memcpy(out->sizes,                 x->sizes,     (x->ndim - 1) * sizeof(size_t));
	memcpy(out->sizes + x->ndim - 1,   y->sizes + 1, (y->ndim - 1) * sizeof(size_t));
	return true;
}       

Value tracer_binop(Environment *e, IrOp op, Value *l, Value *r){
	IrGraph *g = l->valueType == VALUE_TRACER ? l->value.tracer.graph : r->value.tracer.graph;
	IrId x, y;
	if(!as_ir(e, g, l, &x) || !as_ir(e, g, r, &y)) return make_nan(); // Error is reported in as_ir
	
	Shape s = {0};
	bool ok = (op == IR_MATMUL) ? ir_matmul_shape(&g->nodes[x].shape, &g->nodes[y].shape, &s)
													 : ir_broadcast_shape(&g->nodes[x].shape, &g->nodes[y].shape, &s);

	// TODO: Improve this error message
	if(!ok){
		runtime_error(e, "Incompatible shapes while tracing");
		return make_nan();
	}

	return make_tracer(g, ir_emit(g, op, x, y, s, DTYPE_REAL));

}

Value tracer_unop(Environment *e, IrOp op, Value *v){
	IrGraph *g = v->value.tracer.graph;
	IrId x;
	if(!as_ir(e, g, v, &x)) return make_nan();
	return make_tracer(g, ir_emit(g, op, x, IR_NO_INPUT, g->nodes[x].shape, g->nodes[x].dtype));
}
