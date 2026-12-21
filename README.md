
[results.py]:results.py
[refresh_env.py]:refresh_env.py
[mult_gen.py]:mult_gen.py
[fromIRA.py]:fromIRA.py
[AES.py]:AES.py
[Raccoon.py]:Raccoon.py

[complexity.py]:complexity.py
[butterfly_network.py]:butterfly_network.py




# AC26 - Cardinal RP Compiler

This repository contains all the scripts necessary to reproduce the results presented in the paper:

"A Unified Analysis of Refresh Gadgets in the Random Probing Model" by Sonia Belaïd, Victor Normand and Matthieu Rivain, published at Asiacrypt 2026.

Two versions of the paper are available:

- **Proceedings version:** [ASIACRYPT 2026, Springer LNCS](https://doi.org/10.1007/978-3-032-45186-6_5).
- **Full version:** [Cryptology ePrint Archive, Report 2026/2015](https://eprint.iacr.org/2026/2015).

The full version includes an appendix, minor revisions to the main text, and additional figures. Throughout this repository, we refer to the numbering of the full version.

The following table provides the correspondence between the results reproduced by this artifact and their locations in both versions of the paper.

| Function in `results.py` | Full version (ePrint) | Proceedings version |
|---|---|---|
| `compare_refresh_st1()` | Figure 2 | Figure 2 |
| `test_precision_gRPC()` and `test_precision_cRPC()` | Last sentence of Section 5.3 | Last sentence of Section 5.3 |
| `AES_graph(8, 2**-16)` | Figure 6a | Figure 6a |
| `AES_graph(3, 2**-16)` | Figure 6b | Figure 6b |
| `composition_genRPC_ideal_plot()` | Figure 7 | Full version only |
| `compare_raccoon_sign()` | Figure 10 | Full version only |

Results marked as "Full version only" are not included in the proceedings version.

This project reuses files from other MIT-licensed CryptoExperts repositories.

## Dependencies and Execution Environment

This project requires:

- Python 3.13.7
- NumPy, Matplotlib, SciPy, and SymPy.
- A LaTeX installation for rendering the figures.

The reference execution environment uses the following versions:

| Software | Version |
|---|---|
| Python | 3.13.7 |
| NumPy | 2.4.1 |
| Matplotlib | 3.10.8 |
| SciPy | 1.17.0 |
| SymPy | 1.14.0 |

The exact versions of the Python libraries are specified in `requirements.txt`. To install these dependencies, run:

```bash
python3 -m pip install -r requirements.txt
```

On Debian/Ubuntu, the LaTeX dependencies can be installed using:

```bash
sudo apt install texlive-latex-extra texlive-fonts-recommended dvipng
```

All commands should be executed from the root directory of the repository.

Some computations use multiprocessing with up to 16 worker processes. Precomputed results are provided to reduce execution time.

Minor numerical differences may occur across hardware architectures, operating systems, and library versions due to differences in floating-point arithmetic. Minor differences in axis limits and tick locations may also occur across Matplotlib versions, without affecting the computed security bounds.

## Usage

To obtain the graphs used in the paper, please run the following command : 

`python3 results.py`


By default, all figures are generated at the end of the file [results.py]. 
If you want to obtain only some graphs precisely, please comment the adequate 
function, each one is responsible for a figure of the paper, which is 
commented above the function.

```
if __name__ == "__main__" :
  #Responsible of Figure 2 of the full version of the article.
  compare_refresh_st1()

  #Responsible of the last sentence of section 5.3.
  test_precision_gRPC(8, 2**-16)
  test_precision_cRPC(8, 2**-16)


  #Responsible of Figure 6a. of the full version of the article.
  AES_graph(8, 2**-16)

  #Responsible of Figure 6b. of the full version of the article.
  AES_graph(3, 2**-16)

  #Responsible of Figure 7 of the full version of the article.
  composition_genRPC_ideal_plot([2, 3, 4, 5, 6], 2**-5, 16)

  #Responsible of Figure 10 of the full version of the article.
  compare_raccoon_sign()
```

If you intend to change any parameter values, check the function’s documentation 
in [results.py] for a better understanding of what each parameter does.


## Organization of the Repository

  1. [results.py] : Contains the **results** that are exhibited in the paper  
    
        "A Unified Analysis of Refresh Gadgets in the Random Probing Model"
        
        Each function is responsible for one or many graphs of the paper and 
    will be highlighted above the function.

  2. [refresh_env.py] :  Contains the core routines used to evaluate the 
  random probing security of the schemes considered in our paper. It computes
  and manipulates general, cardinal, and UO cardinal RPP/RPC envelopes,
  including their compositions and the corresponding threshold RPC security, for
  every refresh gadget considered in the paper. It also provides implementations
  of the different refresh gadgets, together with analytical formulas and
  validation thanks to IronMask. 


  3. [mult_gen.py] : Computes the **uniform variant of the cardinal RPC
     envelopes** of CardSecMult for any number of shares `n >= 2`. CardSecMult 
     is a multiplication gadget introduced in [BelNorRiv25].
     This file is largely inspired by the `mult_gen.py` file available in the
     following GitHub repository:

     https://github.com/CryptoExperts/AC25-cardinal-rp-compiler

     as well as by the full version of [BelNorRiv25], available at:

     https://eprint.iacr.org/2025/1747.pdf 

  4. [fromIRA.py] : Enables the *parsing* of the output produced by the IronMask
     tool using the *cardRPC* and *genRPC* options, which compute the **cardinal
     RPC envelope** and the **general RPC envelope** of a gadget, respectively. 

   
  5. [AES.py] : Compute the **random probing security of our masked AES
     encryption**, build with *our compiler* described in Section 6 of the
     paper. In addition, it enables to **optimize automatically** the $\gamma$ 
     taken (i.e. the number of iteration in RPRefresh) for each block Subbytes,
     AddRoundKey and MixColumns.
     
     This file is largely inspired by the `AES.py` file available on the GitHub
     repository:

     https://github.com/CryptoExperts/AC25-cardinal-rp-compiler

     It implements formulas from [BelNorRiv25].

  6. [Raccoon.py] : Enables the computation of the **threshold random probing
     composability of our masked implementation of Raccoon**, built using the
     compiler described in Appendix E.1 of our paper. In addition, it enables to
     **optimize automatically** the $\gamma$ taken (i.e. the number of iteration 
     in RPRefresh) for each block in *Raccon-Sign* and *Raccoon-Keygen*. 
     This file is primarily based on the file available at: 
  
     https://github.com/CryptoExperts/EC25-random-probing-Raccoon

     with a few minor modifications to suit our purposes. The paper, denoted
     [BelRivRos25] in the documentation, associated with this GitHub repository 
     is available at: 

     https://eprint.iacr.org/2025/278

  7. [complexity.py] : Enables the computation of the **complexity of the
     schemes** evaluated in our article, namely *AES* and *Raccoon*. It computes 
     the **randomness, addition, and multiplication complexities**, as well as
     the **cost of the permutations**. 
     
     The AES complexity computations are largely inspired by the `complexity.py`
     file available in the following GitHub repository:
     
     https://github.com/CryptoExperts/AC25-cardinal-rp-compiler
     
     The Raccoon complexity computations are largely inspired by the code
     available in the following GitHub repository:
     
     https://github.com/CryptoExperts/EC25-random-probing-Raccoon

  8. [butterfly_network.py] : Enables the computation of the *cardinal RPC
     envelopes* for the *1-stage Butterfly Network*. Then it enables to compute 
     the *threshold RPC security* of the 1-stage butterfly network derived from
     the different envelopes computed.

     This file is largely inspired by the "butterfly_network.py" file available
     on the GitHub repository:

     https://github.com/CryptoExperts/AC25-cardinal-rp-compiler

  9. A repository `prec` containing all the precomputations made for the 
  graphs (which can be removed without any issues).

### IronMask Results (`env_IRA/`)

The `env_IRA/` directory contains the precomputed outputs of IronMask used to validate our analytical and compositional methods. These outputs were obtained as follows:

1. The refresh gadgets studied in the paper were described using the input format supported by IronMask.

2. IronMask was executed using the following commands to compute the cardinal RPC and general RPC tables, respectively:

   ```bash
   ./ironmask cardRPC refresh_type.sage -c x
   ./ironmask genRPC refresh_type.sage -c x
   ```

   Here, `refresh_type.sage` denotes the description of the refresh gadget, and `x` specifies the number of coefficients computed exactly.

3. The outputs of these commands were stored as `.txt` files in the `env_IRA/` directory.

4. The functions provided in `fromIRA.py` parse these files and compute the corresponding cardinal RPC and general RPC envelopes for a given leakage probability.

The current public version of the IronMask repository does not yet include the Python scripts used to generate the `.sage` files describing the refresh gadgets studied in this work in the IronMask input format. These scripts will be made publicly available in a future update of the IronMask repository.

In the meantime, all the IronMask outputs required to reproduce our results are provided in the `env_IRA/` directory. Therefore, installing or running IronMask is not necessary to reproduce the results presented in the paper.

## License

This project is distributed under the **MIT License**.

## AI Acknowledgment

ChatGPT was used to assist with documentation by improving the spelling and
grammar of text originally written by the authors. It was also occasionally used
to generate functions or parts of functions in the [refresh_env.py] file,
particularly those implementing the conversions between cRPP, gRPP, cRPC, and
gRPC, which can be found in the 'Useful Notions' section of the file. All
AI-generated content was reviewed and verified
by the authors. 

##

For any questions, please refer to the **paper** or contact the **authors**.
 


  
  




  
  
  
  
