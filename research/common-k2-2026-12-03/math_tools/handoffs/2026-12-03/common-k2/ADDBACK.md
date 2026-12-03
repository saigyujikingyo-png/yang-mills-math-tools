# 用原十二列读取同源遗漏平方的一部分

主控对 $y=P(Pv-J)$ 证明，真遗漏 $E_2=\langle y,(I-P)y\rangle$ 至少为 $\mathcal D(y)/2+\|(I-P)y\|^2/2$。$\mathcal D$ 是用中片真实外场加权的整列二次型。本卡将第二项直接接到原 $4^3\times224$、$h=a$ 的十二个冻结观测。$v$、$J=(M+R)/64$、$\beta=2.299188$ 和测试目标沿用该轮。实施这一仿射投影时，实际空间词可以事前固定。[场依赖整列定理](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7a1d9a86a3611207297e8a62792cb82b496a189/research/propagated-inner-arms-2026-12-03/scalar/shear_column_field.md) · [原十二列及冻结分析](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1c471bc2db2ff18cc074525ccd362c1e2f3ff85e/research/common-k2-2026-12-03/README.md)

取 $U=(M,R)$，$j=(1,1)^\top/64$，$G_i=(\langle U_l,P^i U_m\rangle)_{lm}$，$\mathbf B_i=(\langle U_l,P^i v\rangle)_l$。定义

$$
\mathbf Y=\mathbf B_3-\mathbf B_4-(G_2-G_3)j,\qquad
L(t)=t^\top\mathbf Y-\tfrac12 t^\top G_2 t.
$$

对任何实 $t$ 令 $\phi=P(t^\top U)$。自伴性给 $\langle\phi,(I-P)y\rangle=t^\top\mathbf Y$，$\|\phi\|^2=t^\top G_2t$。展开遗漏平方，有精确等式

$$
\tfrac12\|(I-P)y\|^2-L(t)
  =\tfrac12\|(I-P)y-\phi\|^2 .
$$

故 $E_2\ge\mathcal D(y)/2+L(t)$，$t=0$ 也可用。对 $t$ 取上确界等于 $(I-P)y$ 在 $\mathrm{span}(PM,PR)$ 上的投影范数平方的一半，奇异 Gram 也适用。只沿 $t$ 与 $j$ 共线变化时，若 $A_2=j^\top G_2j>0$，其上确界为 $[j^\top\mathbf Y]^2/(2A_2)$。在概率区间中用此比值须共同控制分子和非零分母。直接固定 $t$ 时，$L(t)$ 始终是原列的线性差，保留两个混合成本及与主行的同帧协方差。

读取已归档的 128 条链，在 $t=j$ 时，$j^\top\mathbf Y=(0.60180\pm0.31810)10^{-6}$，$A_2=(0.49226\pm0.00509)10^{-6}$，$L(j)=(0.35567\pm0.31806)10^{-6}$。正负号后是整链一标准误，均为事后描述。主档并未保存 $\mathcal D(y)$ 所需的随机外场权及重抽值。若要据此认证 $\langle P^2v,(I-P)P^2v\rangle-W_4/16$，可在独立批逐帧合成 $D_2+\mathcal D(y)/2+L(t)$ 并为总行及其真空修正支付预算。原已冻结 $D_2$ 的 [−1.435535,8.406047]×10⁻⁶ 工作区间照录。该等式也适合换用新的独立训练与验收批来选取 $t$。

将补包解到原发行根目录。下面两条命令分别重建原档描述量及 54 个有理矩阵检查，和编译任意事先选定的两词系数。

~~~sh
python3 -B -m scalar.shear_common_addback
python3 -B -m scalar.shear_common_addback 1/64 1/64
~~~
