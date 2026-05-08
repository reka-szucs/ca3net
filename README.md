## Data-driven network model of CA3 - featuring sequence replay and ripple oscillation

Modified from code repository of the [eLife article _"Hippocampal sharp wave-ripples and the associated sequence replay emerge from structured synaptic interactions in a network model of area CA3"_](https://elifesciences.org/articles/71850)

Part of my thesis work "Observation of neural representational drift in hippocampal network model"

To run:

```powershell
 git clone https://github.com/szucs-reka/ca3net.git
 cd ca3net
 git checkout bsc-thesis
 pip3 install -r requirements.txt
 mkdir figures
 cd scripts
 python generate_spike_train.py  # generate CA3 like spike trains (as exploration of a maze)  
 python stdp.py  # learns the recurrent weight (via STDP, based on the spiketrain)
 python spw_network.py  # creates the network, runs the simulation, analyses and plots results
 python stdp2.py  # adds plasticity during replay (with the same STDP rule)
 python spw_network2.py  # simulates the next replay
```

![](https://raw.githubusercontent.com/KaliLab/ca3net/master/summary.png)


stdp2.py has an environmental variable "RUN_SECONDS" which is 200 s unless defined othervise.
The point of this is that using run.ps1 stdp2.py can be run in a cycle, where "RUN_SECONDS" has a different value on each iteration.
To run spw_network2.py with different lengths of previous offline learning, please set prev_learning_seconds to the desired previous learning time.