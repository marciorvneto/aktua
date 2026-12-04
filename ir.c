#include "core.h"
#include "ir.h"


#define X(n) #n,
const char *const ir_op_names[] = { IR_NODES_LIST };
#undef X
static_assert(LEN(ir_op_names) == IR_OP_COUNT + 1, "ir_op_names out of sync with IrOp");
