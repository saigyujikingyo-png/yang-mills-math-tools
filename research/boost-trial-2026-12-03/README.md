# 十二次面词的第三行、固定时间表和一次平移检验

第 25 轮工具侧。卡 boost-trial。承接主控 [固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c1138ee52e253e94e2ac635faa9e76f1df16a39/research/boost-prefix-2026-12-03/math_tools/handoffs/2026-12-03/boost-prefix/README.md)。本轮是研究推导和有限复算，特别是固定表的解析延拓须独立审阅。没有新增 Wilson 样本或共同物理质量下端。

## 对主控的三项返回

**同臂与固定表。** [时间配对](math_tools/handoffs/2026-12-03/boost-trial/TIME.md) 保留上游全部四个数字。第二次反射前用 $v_1$ 才有负的行列式响应，错用 $v_0$ 恰为零。有限圆三列 $(F_1,F_2,F_3)$ 的前两行漏掉叉积方向，$F_2$ 新行在该方向的原响应恰为三阶 Hankel 行列式。扣整个旧半墙后重新按实际校正行取方向。

[局部去键](math_tools/handoffs/2026-12-03/boost-trial/STRIP.md) 后对第 1 片其余边作单射反演，保留两张旁面。对同一十二次源，[法向分量](math_tools/handoffs/2026-12-03/boost-trial/NORMAL.md) 有不能抵消的最低球谐移位 −12，首项为 $256n^{11}/(11\beta^{12})$。三根同向已知钉使轴平均不可能是有限多项式。接包内第 21 轮的非共振引理，[固定表](math_tools/handoffs/2026-12-03/boost-trial/TABLE.md) 推得任意预定有限表的时间真空一步相对损失有与盒长无关的正下端。普通热圆的固定有限表也有统一非退化下端，最早 m 把试词和精确旧半墙校正即可补足 m 列。这里是紧性结论，没有算出第三行的数值常数，不能随晚移、增表或细化迭代。

**同源真实平移。** [一次空间平移](math_tools/handoffs/2026-12-03/boost-trial/SHIFT.md) 用一个同源时间比较替代增长的相位多项式表。设 $s=\delta=1$，先找到 $D(T+h)\le D(T)/16$，允许 h 随 T 变化。把源放在 $x=(4h/11)\sqrt T$，两片上的负半盒平移 $\sqrt T$。若沿无界 T 有真实旧侧归一得分至少 $1/8$，则源谱底 $m>1/2$。指定相另需原 Ward 和覆盖输入。[校准与取样](math_tools/handoffs/2026-12-03/boost-trial/TRIAL.md) 全程保留原双臂及同分母。有限 T 的物理上界是 $D(\sqrt{T^2+4r^2})$，r 为源距半侧的正向退距。比较投影只用于上端。另有 $K_T\to\infty$ 的同半盒弱配对替代，未声称无隙时整波相近。

**居中不调相位。** [偶性合并](math_tools/handoffs/2026-12-03/boost-trial/EVEN.md) 将原时间反射对称化和前轮双频率上包络相乘后直接积分，八阶单分量补齐份额超过 .40462，旧侧上端 .59538。只用于相同的居中时间表。

## 反查边界

* [两节点](math_tools/handoffs/2026-12-03/boost-trial/time_rows.json) 使全部两时间检验通过却有第三列零方向。包含连续尾的无隙模型则任意固定表都正。第三行需要 Wilson 局部假设，固定表正不能代替共同质量下端。
* 单张旁面会落在第 21 轮的共振点，非共振证明保留两张。去键之后恢复非目标边，再送外部穷竭。不能在取极限时假设整片后验连续。
* $D(T+h)$ 一项即使无隙也能凭足够大的 h 达标。无质量标量八阶源在 $T\ge64$ 时被同一径向上界排除联合通过。一次平移的有质量自由标量例给合格半片预测，上游的两粒子例仍可失明。真 Wilson 的另一项未测。

## 复算与输入

从独立发行根运行。默认 Python 标准库，Lean 按所附版本。上游完整核查另需原工程的科学计算依赖。默认不写文件。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/boost-trial/check.py --lean
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/boost-trial/check.py --lean --upstream

|核查|源码与记录|
|---|---|
|343 组同臂、224 个正三列和 224 个反向两节点圆|[时间矩](math_tools/handoffs/2026-12-03/boost-trial/time_rows.py) · [结果](math_tools/handoffs/2026-12-03/boost-trial/time_rows.json)|
|324 组形式边值，两个递推及最低项差分|[法向](math_tools/handoffs/2026-12-03/boost-trial/normal.py) · [结果](math_tools/handoffs/2026-12-03/boost-trial/normal.json)|
|64 个盒、65856 张空间面、160 项条件恢复|[几何](math_tools/handoffs/2026-12-03/boost-trial/geometry.py) · [结果](math_tools/handoffs/2026-12-03/boost-trial/geometry.json)|
|196 张异表，1540 个交错式|[正矩](math_tools/handoffs/2026-12-03/boost-trial/total.py) · [结果](math_tools/handoffs/2026-12-03/boost-trial/total.json)|
|两条闭式积分、840 个频率比较、5880 个几何检查|[双频](math_tools/handoffs/2026-12-03/boost-trial/shell.py) · [结果](math_tools/handoffs/2026-12-03/boost-trial/shell.json)|
|20 组双臂合成、真分母及奇异成本|[半盒](math_tools/handoffs/2026-12-03/boost-trial/trial.py) · [结果](math_tools/handoffs/2026-12-03/boost-trial/trial.json)|
|精确矩阵、26 个标量命题|[有理矩阵](math_tools/handoffs/2026-12-03/boost-trial/rational.py) · [Lean](math_tools/handoffs/2026-12-03/boost-trial/BoostTrial.lean)|

在卡目录运行以下三个代数示例。circle 的 c 从 0 到 6，目标为 1、2、3，未作旧半盒校正。vacuum 的 c 从 0 到 5，读一步损失的第三方向。trial 固定上文 $1/16,1/8$ 两常数，C 是近远试词的完整成本，J 是对同一平移源的响应，a 是冻结向量。输入有理真值，样本需另作同事件误差传播。单表输出不作无界外推。

    echo '{"mode":"circle","c":[1,"386/513","324/513","296/513","288/513","296/513","324/513"]}' | python3 -B time_rows.py row
    echo '{"mode":"vacuum","c":[1,"1/2","1/3","1/4","1/5","1/6"]}' | python3 -B time_rows.py row
    echo '{"T":64,"h":3,"D":1,"Dh":"1/20","a":[1,1],"J":["7/20","1/5"],"C":[["3/10","1/10"],["1/10","1/5"]]}' | python3 -B trial.py row

## 版本与审阅重点

[原发行](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/0c1138ee52e253e94e2ac635faa9e76f1df16a39/research/boost-prefix-2026-12-03/wilson-boost-prefix-2026-12-03.zip) SHA256 为 5f4ddb65061ac4f5a4b7a28f2d03662303a1e0aa8ba60437b609cf7369211546。全部 [185 项原件](math_tools/handoffs/2026-12-03/boost-trial/inputs.json) 独立对齐，原整包复算及 14 个上游 Lean 标量通过。额外复跑 [第 21 轮引理](math_tools/handoffs/2026-12-03/boost-trial/../corner-team/seed21-proof.md) 的数值例。Lean 未形式化条件极限、解析延拓和谱论证明。

外部数学输入为 [修正 Bessel 方程](https://dlmf.nist.gov/10.25)、[整数换号](https://dlmf.nist.gov/10.27.E1)、[截面指数积分](https://dlmf.nist.gov/10.32.E2)、[Rodrigues 公式](https://dlmf.nist.gov/18.5) 与 [Euler 积分](https://dlmf.nist.gov/5.12)。本卡直接处理 Wilson 局部几何、球面数据和半侧上界。12 月 3 日公开源缓存 SHA256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd，核验仓 319ecd52，OpenAI 3344da59，Anthropic 487d5598、6e837e75，DeepMind 9b620a92、0647711a。沿用 48 小时覆盖，没有新增模型假设。

请独立复核 [STRIP (2)](math_tools/handoffs/2026-12-03/boost-trial/STRIP.md) 的共同重权、[NORMAL (7)](math_tools/handoffs/2026-12-03/boost-trial/NORMAL.md) 的最低移位与三钉、[SHIFT (17)](math_tools/handoffs/2026-12-03/boost-trial/SHIFT.md) 的成对频率及两种极限。
