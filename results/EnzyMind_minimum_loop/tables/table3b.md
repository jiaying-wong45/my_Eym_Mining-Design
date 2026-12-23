# 表 3B　小规模历史实验面板

开发回放，四轮预算。Top1 和 Top2 分开运行。MRR 使用 Top2 对应的完整可评分排名。

| 方法 | A00 P@1 | A00 P@2 | A00 MRR | Top1 有效查询数 | Top2 有效查询数 |
| --- | --- | --- | --- | --- | --- |
| R7 Adaptive |  |  |  | 0 | 0 |
| Current Agent |  |  |  | 0 | 0 |
| EzHit | 1 | 0.5 | 1 | 5 | 5 |
| EnzymeCAGE | 0.8 | 0.5 | 0.85 | 5 | 5 |
| EZSpecificity | 0.4 | 0.3 | 0.55 | 5 | 5 |
| CatPred | 0.8 | 0.5 | 0.86666667 | 5 | 5 |
| Fixed Fusion | 0.6 | 0.6 | 0.8 | 5 | 5 |
| Adaptive Model Selection | 1 | 0.6 | 0.8 | 5 | 5 |
| Adaptive Ranking | 0.6 | 0.5 | 0.76666667 | 5 | 5 |
| Full Agent | 1 | 0.5 | 0.76666667 | 5 | 5 |
