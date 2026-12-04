# 数学预印本与计算证书

[English](README.md) · [复算指南](REPRODUCIBILITY.md)

**[Conway 综合稿](collections/conway/main.pdf)** 开头排除了三阶自同构，接着给出二阶作用不动点的七格上界和全图的网格计数。若 99 图存在，自同构群只能平凡或为二阶。最后 146,872 张轨道表有两套行生成程序的完整重放记录，两套程序共用部分剪枝。图的存在性仍开放。[原始三阶稿](papers/conway-order-three/main.pdf) · [不动点与三角形接触](papers/conway-red-lines/main.pdf) · [全图计数](papers/conway-grids/main.pdf)

**[三元 Hamming 图](papers/conway-hamming/main.pdf)** 给出了 Guseinov 嵌入问题的否定答案。即使删去至多三点，三维三元 Hamming 图仍不能嵌入 Conway 图。最小宿主阶数 243 可以实际达到。

**[Hinrichs–Vybíral 猜想 6](papers/hinrichs-vybiral/main.pdf)** 的 35 项反例可以直接用整数加乘复算。原不等式要求平方范数至少为 27900/7，实际值为 3976。[整数验证器](papers/hinrichs-vybiral/verify.py) · [Lean 证明](papers/hinrichs-vybiral/FiniteWitness.lean)

**[九维帽集](papers/cap-rigidity/main.pdf)** 给出相对于 Holden 1104 点构造的局部刚性。任何更大的帽集必须至少删掉 36 个旧点。对论文规定的逐地址删点、平移模型，大小至多为 1104−⌈D/2⌉。本项目未构造 1105 点帽集。

**[哥德巴赫相关工作](README.md#goldbach-related-estimates)** 涵盖长短除数项、光滑模数、多项式取值、剩余类和有限核验。各稿分别说明无条件定理、RH/GRH 假设、改变素数权重的模型与截至 14 亿的计算。强哥德巴赫猜想仍未解决。

论证、写作与代码来自受人委托的 OpenAI Codex。仓库保留了外部文献、构造与数据许可证的归属，这些成果尚待人类同行评审。
