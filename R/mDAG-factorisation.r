library(dagitty)
library(dosearch)

mDAG <- dagitty(
    "dag {
    A [exposure]
    A2 [exposure]
    L
    L2
    M_A
    M_A2
    M_L2
    Y [outcome]
    Y2 [outcome]
    A -> A2
    A -> L2
    A -> Y
    A -> Y2
    A2 -> Y2
    L -> A
    L -> L2
    L -> M_A
    L -> M_L2
    L -> Y
    L -> Y2
    L2 -> A2
    L2 -> Y2
    L2 -> M_A2
    Y -> L2
    Y -> Y2
}"
)
data <- "P(A,A2,L,L2,M_A,M_A2,M_L2,Y,Y2)"
graph <- mDAG
query <- "P(Y2)"
dosearch(data, query, graph, missing_data = "M_A : A, M_A2 : A2, M_L2 : L2")
