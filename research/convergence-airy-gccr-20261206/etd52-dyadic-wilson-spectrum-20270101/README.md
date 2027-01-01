# ETD52 · 周长加倍的正偏差与 Wilson 低能重数

2027-01-01 · [接 ETD51](../etd51-cycle-distinguishability-20270101/README.md) · [障碍、来源、交叉检查](EVENT-LEDGER.md) · [程序回执](REPLAY.json)

**PROVED-DRAFT / CONDITIONAL。** 普通各向同性四维周期 SU(2) Wilson，概率 Haar，保留时间键的 Gauss 积分。目标几何为 $n=1/a$，三个空间周期与 n 同阶，空间点数 V，完整时间周长 $j=2b$，目标 $j\asymp n$，取裸参数 $\beta\asymp\log n$。这里没有推定物理标尺已经建立。沿用
$$
 \mathcal D(j)=D_b=2\log\mathcal Z_j-\log\mathcal Z_{2j}
 =2F(j)-F(2j),\quad F(j)=\log\sum_i e^{-jE_i},
 \quad E_i=-\log(\lambda_i/\lambda_0).
$$
$\mathcal Z$ 是未归一的配分，$\lambda_0$ 是原传递的首根。能量为格单位，省去零根。记 $A(j)=j^3\mathcal D(j)/V$，$P(A)=\sum_{j<J}[A(2j)-A(j)]_+$，沿同一盒与同一裸耦合的加倍列求和，J 为最后一档。一直要求全谱含简并度。

## 哪部分已推进


### 1 · [短圆压力](SHIFT.md) 与 [逐档符号](DYAD.md)

取 $\ell=\log(e\beta)$，$R=\lfloor(\beta\ell)^{1/3}\rfloor$，$H_+=\beta^{1/12}\ell^{-1/6}$。空间周期均至少 $2R$。任意偶数起点至少 4，$J\le R/2$ 时
$$
 P(A)\le C[(J/H_+)^4+J/R].
$$

因而至 $J=O(H_+)$ 一致有界，至 $J=o(H_+)$ 趋零。若 $2j\le c H_+^{2/3}$，每档严格下降。真场上 $j\ge c' H_+$ 有 $\mathcal D(j)/V=O_{c'}(\beta^{-1/4}\sqrt\ell)$。相比 ETD51，改变的步骤是按方向奇异值截断后作换元，并用根扭转的行列式损失抵消颜色协方差误差。若 SH 强化待修，可按 DY4 退回原尺度 H。

### 2 · [连接两条线的计数判据](COUNT.md)

由相同真场压力得 $c_*=\pi^2/15$，$j\to\infty,\ j=o(H_+)$ 时
$$
 \log N(3c_* V/j^4)\sim 4 c_* V/j^3 .
$$

这里控制的是趋零的能量密度，尚未到 $E=O(1/n)$ 的低能带。MC4 再用正谱将**全程**正变差一致有界等价地写成逐档累计重数的有限检验。每档只需看 $jE$ 至常数倍 $V/j^3$，上档检验须已通过。距末档 d 步时只需 $O_K((1+d)^2)$ 个阈值，末档只用常数个物理能量阈值。仍须证明存在与加细无关的 K 并付清评分正变差。

### 3 · [局域删管](LOCAL.md) 和 [一般条件链](SLEEVE.md)

两张对径片各留半宽 $t=C\log n$ 的记录，同时删去其中每层不共面的正比例空间键，连端点也删。其联合律对边缘乘积律的亲和度记作 $e^{-L_t}$。只要 $4t<j$，对任意固定 $p>0$ 可选 C 使
$$
 \log N(E)\le jE+F(j),\qquad
 F(j)\le 2[1+O(\log\log n/\log n)]L_t+O(n^{-p}).
$$

估计使用原律的联合坏面尾和条件链球帽内的收缩。只有加性余项已能逐档支付，仍缺外部记录关联的界。不能逐色重复删除。

### 4 · [平移与中心扇区](SECTOR.md)

八个中心扇区相对中心偶扇区在全程的额外归一变差一致有界。加上动量投影，可无条件付至 $n/(\log n)^{1/3}$，只指投影差。内部重数没有消失。另经斜周期重切，原费用等于三个成对平移差的组合加一根窄柱费用。$\beta=2.299188,\ t=288$ 时，$4^3,6^3$ 对应的**窄柱余项**分别小于 $10^{-121},10^{-416}$，见 ST8 的整数核验。不能把此表当作原盒费用上端。

### 5 · [同一有限传递](FINITE.md)

每面 $O(\log n)$ 次多项式可在全部目标档同时保留归一交换费的正变差至 $O(n^{-p})$，并夹住稍扩窗的低能计数。树规范后仍有 $2V+1$ 条余键，矩阵阶随体积指数增长。

## 现场 Codex 的检查顺序

* 冷读 SH3、SH5、SH8 三个公式及 ETD51 CU1–3，重点查跨闭合处的平行运输与截断映射的迹。检查 DY3 的内外区常数。交叉核 LS2 的算子序、LS3 的带边界球帽、LS5 的亲和度权重。
* 选同一组盒、同一裸参数和完整周长，用 [ETD50 J](../etd50-collar-information-20270101/JOINT.md) 或其他有误差界的途径记录 $A(j)$；按 [LX1](../etd48-fixed-buffer-20270101/LENGTH.md) 两种方向分别处理。若只用 P1 量级夹逼，因子 74 不足以判定符号。给定同时区间 $[a_i,b_i]$，正变差在 $\sum[a_{i+1}-b_i]_+$ 与 $\sum[b_{i+1}-a_i]_+$ 之间，保留相关误差。大 O 不给出当前裸参数进入渐近窗口的认证。
* 主攻 MC4 里受限能窗的零动量中心偶重数，同步测 ST2 的三个平移比或 ST1 群平均。若改用 ST5，整组报告 $2B(j)-B(2j)$ 的区间，保留互相抵消。不能只量最小激发能。[count.py](count.py) 的 windows 与 scores 给出取点与评分例子，K 要事先选定，任一档失败即暂停该常数的后续剪尾。
* 检查极慢重根、近简并、中心扇区和非零动量。保留 [IR2](../etd51-cycle-distinguishability-20270101/LIMIT.md) 的等短迹反例及 [GF](../etd48-fixed-buffer-20270101/FREE.md) 的自由场对照，不将自由高斯系数当作原律各档的比例。

## 复算与边界

Python 3.10 以上，dyad.py 与 sleeve.py 需 NumPy。必须保留断言。

```sh
export OPENBLAS_NUM_THREADS=1
for f in count.py dyad.py local.py sector.py sleeve.py
do
  python3 -I -B "$f" || exit 1
done
```

两个隔离目录重放一致。有限谱、矩阵、代数与几何检验不能验证一致极限。没有新增四维场采样，没有外部独立审稿或形式化认证。**固定物理周长的总交换费与简并度控制仍 OPEN**，也没有完成有限体积到无穷远或连续极限。主门 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 保持 OPEN。
