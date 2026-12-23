# 各方法的查询覆盖与缺项

统计实际送入评价器的查询。数据划分和未送入的查询以配置及运行日志为准。

| 数据集 | 划分 | K | 轮数上限 | 运行方式 | 方法 | 查询数 | 有效查询数 | 无 P@K 查询数 | 平均可评分候选数 | 平均候选数 | 无 P@K 原因 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A00 | 开发 | 1 | 2 | 缓存回放 | All Models | 5 | 0 | 5 |  |  | nine_model_cost_reference ×5 |
| A00 | 开发 | 1 | 2 | 缓存回放 | CatPred | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | DEKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | DLKcat | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | EZSpecificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | EnzymeCAGE | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | EzHit | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | NetSolP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | TmProt | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | UniKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | R7 Adaptive | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 1 | 2 | 缓存回放 | Current Agent | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 1 | 2 | 缓存回放 | Fixed Fusion | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | Adaptive Model Selection | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | Adaptive Ranking | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | Full Agent | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 2 | 缓存回放 | fixed_equal_calls | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | All Models | 5 | 0 | 5 |  |  | nine_model_cost_reference ×5 |
| A00 | 开发 | 1 | 3 | 缓存回放 | CatPred | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | DEKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | DLKcat | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | EZSpecificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | EnzymeCAGE | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | EzHit | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | NetSolP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | TmProt | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | UniKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | R7 Adaptive | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 1 | 3 | 缓存回放 | Current Agent | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 1 | 3 | 缓存回放 | Fixed Fusion | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | Adaptive Model Selection | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | Adaptive Ranking | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | Full Agent | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 3 | 缓存回放 | fixed_equal_calls | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | All Models | 5 | 0 | 5 |  |  | nine_model_cost_reference ×5 |
| A00 | 开发 | 1 | 4 | 缓存回放 | CatPred | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | DEKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | DLKcat | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | EZSpecificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | EnzymeCAGE | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | EzHit | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | Fixed Evidence Control | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | NetSolP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | TmProt | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | UniKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | R7 Adaptive | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 1 | 4 | 缓存回放 | Current Agent | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 1 | 4 | 缓存回放 | Fixed Fusion | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | Adaptive Model Selection | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | Adaptive Ranking | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | Full Agent | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | fixed_equal_calls | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | w/o Kinetics | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | w/o Reaction Specificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 1 | 4 | 缓存回放 | w/o Substrate Specificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | All Models | 5 | 0 | 5 |  |  | nine_model_cost_reference ×5 |
| A00 | 开发 | 2 | 2 | 缓存回放 | CatPred | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | DEKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | DLKcat | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | EZSpecificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | EnzymeCAGE | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | EzHit | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | NetSolP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | TmProt | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | UniKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | R7 Adaptive | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 2 | 2 | 缓存回放 | Current Agent | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 2 | 2 | 缓存回放 | Fixed Fusion | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | Adaptive Model Selection | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | Adaptive Ranking | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | Full Agent | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 2 | 缓存回放 | fixed_equal_calls | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | All Models | 5 | 0 | 5 |  |  | nine_model_cost_reference ×5 |
| A00 | 开发 | 2 | 3 | 缓存回放 | CatPred | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | DEKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | DLKcat | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | EZSpecificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | EnzymeCAGE | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | EzHit | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | NetSolP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | TmProt | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | UniKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | R7 Adaptive | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 2 | 3 | 缓存回放 | Current Agent | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 2 | 3 | 缓存回放 | Fixed Fusion | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | Adaptive Model Selection | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | Adaptive Ranking | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | Full Agent | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 3 | 缓存回放 | fixed_equal_calls | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | All Models | 5 | 0 | 5 |  |  | nine_model_cost_reference ×5 |
| A00 | 开发 | 2 | 4 | 缓存回放 | CatPred | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | DEKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | DLKcat | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | EZSpecificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | EnzymeCAGE | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | EzHit | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | Fixed Evidence Control | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | NetSolP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | TmProt | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | UniKP | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | R7 Adaptive | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 2 | 4 | 缓存回放 | Current Agent | 5 | 0 | 5 |  |  | no_verified_exact_panel_ranking ×5 |
| A00 | 开发 | 2 | 4 | 缓存回放 | Fixed Fusion | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | Adaptive Model Selection | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | Adaptive Ranking | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | Full Agent | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | fixed_equal_calls | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | w/o Kinetics | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | w/o Reaction Specificity | 5 | 5 | 0 |  |  |  |
| A00 | 开发 | 2 | 4 | 缓存回放 | w/o Substrate Specificity | 5 | 5 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | All Models | 3 | 0 | 3 |  |  | nine_model_cost_reference ×3 |
| A03 | 开发 | 5 | 2 | 缓存回放 | CatPred | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | DEKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | DLKcat | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | EZSpecificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | EnzymeCAGE | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | EzHit | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | NetSolP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | TmProt | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | UniKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | R7 Adaptive | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 5 | 2 | 缓存回放 | Current Agent | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 5 | 2 | 缓存回放 | Fixed Fusion | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | Adaptive Model Selection | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | Adaptive Ranking | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | Full Agent | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 2 | 缓存回放 | fixed_equal_calls | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | All Models | 3 | 0 | 3 |  |  | nine_model_cost_reference ×3 |
| A03 | 开发 | 5 | 3 | 缓存回放 | CatPred | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | DEKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | DLKcat | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | EZSpecificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | EnzymeCAGE | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | EzHit | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | NetSolP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | TmProt | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | UniKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | R7 Adaptive | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 5 | 3 | 缓存回放 | Current Agent | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 5 | 3 | 缓存回放 | Fixed Fusion | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | Adaptive Model Selection | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | Adaptive Ranking | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | Full Agent | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 3 | 缓存回放 | fixed_equal_calls | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | All Models | 3 | 0 | 3 |  |  | nine_model_cost_reference ×3 |
| A03 | 开发 | 5 | 4 | 缓存回放 | CatPred | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | DEKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | DLKcat | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | EZSpecificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | EnzymeCAGE | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | EzHit | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | Fixed Evidence Control | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | NetSolP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | TmProt | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | UniKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | R7 Adaptive | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 5 | 4 | 缓存回放 | Current Agent | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 5 | 4 | 缓存回放 | Fixed Fusion | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | Adaptive Model Selection | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | Adaptive Ranking | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | Full Agent | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | fixed_equal_calls | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | w/o Kinetics | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | w/o Reaction Specificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 5 | 4 | 缓存回放 | w/o Substrate Specificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | All Models | 3 | 0 | 3 |  |  | nine_model_cost_reference ×3 |
| A03 | 开发 | 10 | 2 | 缓存回放 | CatPred | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | DEKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | DLKcat | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | EZSpecificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | EnzymeCAGE | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | EzHit | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | NetSolP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | TmProt | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | UniKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | R7 Adaptive | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 10 | 2 | 缓存回放 | Current Agent | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 10 | 2 | 缓存回放 | Fixed Fusion | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | Adaptive Model Selection | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | Adaptive Ranking | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | Full Agent | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 2 | 缓存回放 | fixed_equal_calls | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | All Models | 3 | 0 | 3 |  |  | nine_model_cost_reference ×3 |
| A03 | 开发 | 10 | 3 | 缓存回放 | CatPred | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | DEKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | DLKcat | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | EZSpecificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | EnzymeCAGE | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | EzHit | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | NetSolP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | TmProt | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | UniKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | R7 Adaptive | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 10 | 3 | 缓存回放 | Current Agent | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 10 | 3 | 缓存回放 | Fixed Fusion | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | Adaptive Model Selection | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | Adaptive Ranking | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | Full Agent | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 3 | 缓存回放 | fixed_equal_calls | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | All Models | 3 | 0 | 3 |  |  | nine_model_cost_reference ×3 |
| A03 | 开发 | 10 | 4 | 缓存回放 | CatPred | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | DEKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | DLKcat | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | EZSpecificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | EnzymeCAGE | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | EzHit | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | Fixed Evidence Control | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | NetSolP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | TmProt | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | UniKP | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | R7 Adaptive | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 10 | 4 | 缓存回放 | Current Agent | 3 | 0 | 3 |  |  | no_verified_exact_panel_ranking ×3 |
| A03 | 开发 | 10 | 4 | 缓存回放 | Fixed Fusion | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | Adaptive Model Selection | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | Adaptive Ranking | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | Full Agent | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | fixed_equal_calls | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | w/o Kinetics | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | w/o Reaction Specificity | 3 | 3 | 0 |  |  |  |
| A03 | 开发 | 10 | 4 | 缓存回放 | w/o Substrate Specificity | 3 | 3 | 0 |  |  |  |
