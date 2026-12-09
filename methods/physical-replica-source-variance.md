# 完整物理副本与条件源方差

状态：**PROVED-DRAFT interfaces / OPEN uniform contraction**。2026-12-09。

## 实际输入

固定有限空间格上的完整物理 Wilson 算子为 (A=M P_GK_eta M)，(AOmega=lambda_0Omega)。保留所有空间作用、静态背景、Gauss 约束和电中心扇区。以 (pi=Omega^2dU) 及完整 (A^N) 核定义真实 Doob 算子 (P_N)。源由 (psimapsto f=psi/Omega) 等距转换，不能在外层测度中删除 Perron 因子。

## 完整副本通道

在 (r) 个实际独立副本及 (S_r) 标准表示 (V_r={v:sum v_i=0}) 上，实际排列后验给出矩阵响应。其通道 (mathcal T_N^{(r)}=(P_N^{otimes r}otimes I)mathsf E_r) 使用真实正交群平均 (mathsf E_r)。对中心化源，

[
J_rf=(r-1)^{-1/2}sum_j(e_j-mathbf1/r)f(x_j),quad
|J_rf|=|f|,quad mathcal T_N^{(r)}J_rf=J_rP_Nf,quad
|mathcal T_N^{(r)}|=|P_N|_{1^perp}|.
]

全反对称的三副本行列式仅控制谱比乘积，不能替代此完整标准表示。两个副本谱对应与并行 ETD38 R1 合并归功；本轮新的 EX4 给出完整 (rge3) 物理标准表示。实际三副本六权重必须满足偶排列乘积等于奇排列乘积；任意矩阵混合不是合法实际后验。

## 完整桥与源方差

令 (B=DR)，(D) 是同一实际边缘下可逆 Markov 核，(R(y,x)=R(x,y)^*)、(|R|le1)。使用完整桥积分 (R_m=B^m/D^m)，而非逐步取绝对值。相应 CP 映射满足 (mathcal C_mmathcal C_n-mathcal C_{m+n}succeq_{
m CP}0)。完整源恒等式为

[
|F|^2-|B^mF|^2=mathcal L_m(F)+mathcal E_m(F),qquad
mathcal L_m,mathcal E_mge0.
]

(mathcal L_m) 是响应幅度损失，(mathcal E_m) 是同一桥起点下两个终点输运源的条件方差。有限源 Gram 必须保留 (G_{
m propagated}=G-L-E) 的全部矩阵。直接 (N) 层实际参考与逐层参考的 (N) 次桥应按证明中的对应定义使用，不得混用分母。

## 尚未证明的物理验收

令 (E_	heta^pi) 为 (A/lambda_0) 的真实物理谱窗口在 Doob 空间中的像，(	heta(a)=e^{-aE_*})、(N(a)a	o	au>0)。需要

[
mathcal L_N(J_rf)+mathcal E_N(J_rf)gedelta|f|_pi^2,quad
finoperatorname{Ran}E_{	heta(a)}^picap1^perp,quad 0<deltale1,
]

其中 (delta) 对细化一致。若能支付这个输入，正交高能补空间由谱演算支付，从而

[
|P_N|_{1^perp}|lemax{sqrt{1-delta},e^{-NaE_*}}<1.
]

该一致下界目前 **OPEN**。Gaussian 匹配后验可在固定完整谱隙下趋于锁定，因此无符号后验占有率不是必要条件。小图、固定空间格各向异性极限、低阶迹、有限界面秩和局部条件超额均不能代替此输入。空间延伸、真空与连续场匹配仍须继续证明。

## 证据与归功

21 次真实执行、14 次保留新返回、20 次配额短缺 6 次。EX1/EX2/L4/T4/T5/IC5/IC6 去重归零。四个冻结程序的新目录重跑均通过；无外部独立模型／人工审计、Lean 或四维区间谱认证。

[完整中文报告](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/README.md) · [完整物理源适配](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/PHYSICAL-ADAPTER.md) · [最终事件账本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/EVENT-LEDGER.json) · [四程序冻结重跑](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/REPLAY.json) · [主文献及读取范围](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/SOURCES.md) · [未完成输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/OPEN-INPUTS.md)
