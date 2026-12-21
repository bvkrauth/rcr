# rcr/stata: RCR package for Stata

This folder contains the Stata **rcr** package.

## Installation

### Current general release

The current general release of the package can be obtained by executing the
Stata command:

```stata
net install rcr, from("https://raw.githubusercontent.com/bvkrauth/rcr/master/stata/")
```

Future general releases will also be posted to that address, so you will be able
to update using Stata's `adoupdate` command. See [NEWS.md](NEWS.md) for the
changes in each release.

### Other installation options

#### Package description

You can view a package description without installing by executing the Stata
command:

```stata
net describe rcr, from("https://raw.githubusercontent.com/bvkrauth/rcr/master/stata/")
```

#### Mirror site

This is the official site for the package. However, it was originally located on
my SFU website and some users have installed it from that location. I will
continue to mirror the package there so that `adoupdate` will update those
users.

To install from the SFU site, execute the Stata command:

```stata
net install rcr, from("https://www.sfu.ca/~bkrauth/code")
```

### Earlier releases

Earlier releases can be found at <https://github.com/bvkrauth/rcr/releases>.

You can install any of them by unzipping the associated zip file and copying the
contents of the *Stata* folder to your working directory or any folder in
Stata's ado-path (use `adopath` to find a list of such folders).

## Usage

To see how the command works, you can call `help rcr`.  You can also download
and execute a sample file by executing the Stata commands:

```stata
net get rcr, from(""https://raw.githubusercontent.com/bvkrauth/rcr/master/stata/")
do rcr_example
```

## Technical notes

The `rcr` command is a wrapper to an external (non-Stata) program that does the
key calculations. There are two versions of this external program: a Python
module, and an older Fortran executable. When possible, the command will use the
Python module.

### Windows

The Python module *rcrbounds.py* will be used if you have:

- Stata version 16 or higher.
- Python 3.11 or higher installed (and Stata can find it).
- All required Python modules installed.

The Fortran executable *rcr.exe* will be used otherwise.

Use the Stata command `rcr_config` to check your configuration and get advice on
how to fix it.

Stata's Python integration does not work if Stata's temporary folder
(`c(tmpdir)`) has a space in its path. In that case `rcr` falls back to the
Fortran version and says so. To use Python, set the `STATATMP` environment
variable to a folder whose path has no spaces, and restart Stata.

### Linux

The Python module *rcrbounds.py* will be used if you have:

- Stata version 16 or higher.
- Python 3.11 or higher installed (and Stata can find it).
- All required Python modules installed.

The Fortran executable *rcr* will be used otherwise. Thanks to Tyler Ransom for
porting the Fortran code to Linux.

If the supplied executable does not work, you may need to compile from source or
configure libraries. Please see the
<https://github.com/bvkrauth/rcr/tree/master/src> folder for details and advice.

Use the Stata command `rcr_config` to check your configuration and get advice on
how to fix it.

### MacOS

The Python module *rcrbounds.py* will be used if you have:

- Stata version 16 or higher.
- Python 3.11 or higher installed (and Stata can find it).
- All required Python modules installed.

Unfortunately, there is no MacOS executable of the Fortran version, so the
requirements above must be satisfied to use the `rcr` command.

Use the Stata command `rcr_config` to check your
configuration and get advice on how to fix it.

## Support

Please feel free to email me at <bkrauth@sfu.ca> with questions, bugs, or
feature requests.  You can also add bugs or feature requests as [Github
Issues](https://github.com/bvkrauth/rcr/issues).
