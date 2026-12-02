# 生产前时间片积分自检

最初实现把预测中点处的左 Lie 代数元直接作用在旧链接上。小随机规范场的坐标反射检查出现 \(2.34\times10^{-4}\) 误差。正式热浴在此自检之后才会启动，本次失败没有生成任何正式样本。改用嵌入四元数球面的二阶显式中点，每一步都归一化，三维 Wilson 流、物理流时、步数、观测及抽样预设不变。

设边场的四个空间 staples 之和为 \(H\)，切向速度 \(D(U)=H-(H\cdot U)U\)。预测 \(W=\operatorname{normalize}(U+\epsilon D(U)/2)\)，校正 \(U'=\operatorname{normalize}(U+\epsilon D(W))\)，只读完整的旧场或完整的预测场。四元数取逆、固定左右规范变换均为实正交映射，故它们与每一步严格交换。线性横向 Abelian Fourier 模的预期一步乘子为 \(1-\epsilon\hat p^2+\epsilon^2\hat p^4/2\)。
