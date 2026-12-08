# bubble-nucleation

A simple simulation used for determining the critical fractional volume of bubbles for percolation to occur in a cosmological phase transition. 

The condensed details of the simulation are as follows. The bubble placing algorithm is based on the simulation methods by Enqvist et al. (<https://doi.org/10.1103/PhysRevD.45.3415>). The percolation checking is based on finding cluster of bubbles with Depth-first search algorithm and checking whether the found cluster wraps around the periodic volume.

To be maybe published in as a paper, this is by no means the most optimal way of doing this, but it seems to work good enough maybe.

## Usage
See for a start
```
python run.py --help
```
### Example

Example of running the simulation for equal sized spheres and computing the critical fractional volume from the finite scaling. This is using 10 threads and 500 repeats for total of 5000 trials with volume sizes from 20 to 80 with steps of 5.

```
python run.py --transition="equal_size" -j 10 -n 500 -b 20 80 --step=5 -r 1
```
To plot the data run
```
python run.py --transition="equal_size" --input=[Folder with the data files] --plot
```

This should display two plots one after another, first the finite scaling, which should give a result of ~0.289ish, then the scaling to find nu value. 
