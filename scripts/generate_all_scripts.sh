# MAP
python3 generate_scripts.py \
	--uai-dir $HOME/fabe/datasets/map/protein/ --aux-dir mmap --log mmap-log --script-dir mmap-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib-mmap --toulbar2 $HOME/toulbar2/toulbar2.sh \
	--kinds map easy hard \
	--i-bounds 2
python3 generate_scripts.py \
	--uai-dir $HOME/fabe/datasets/map/pedigree/ --aux-dir mmap --log mmap-log --script-dir mmap-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib-mmap --toulbar2 $HOME/toulbar2/toulbar2.sh \
	--kinds map easy hard \
	--i-bounds 10
python3 generate_scripts.py \
	--uai-dir $HOME/fabe/datasets/map/grid/ --aux-dir mmap --log mmap-log --script-dir mmap-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib-mmap --toulbar2 $HOME/toulbar2/toulbar2.sh \
	--kinds map easy hard \
	--i-bounds 10

# WCSP
python3 generate_scripts.py \
	--wcsp-dir $HOME/fabe/datasets/wcsp/mastermind/ --aux-dir wcsp/ --log wcsp-log --script-dir wcsp-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib --toulbar2 $HOME/toulbar2/toulbar2.sh --cplex $HOME/cplex222/cplex/bin/x86-64_linux/cplex.sh \
	--i-bounds 8 12 16
python3 generate_scripts.py \
	--wcsp-dir $HOME/fabe/datasets/wcsp/iscas89/ --aux-dir wcsp/ --log wcsp-log --script-dir wcsp-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib --toulbar2 $HOME/toulbar2/toulbar2.sh --cplex $HOME/cplex222/cplex/bin/x86-64_linux/cplex.sh \
	--i-bounds 8 12 16
python3 generate_scripts.py \
	--wcsp-dir $HOME/fabe/datasets/wcsp/spot5/ --aux-dir wcsp/ --log wcsp-log --script-dir wcsp-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib --toulbar2 $HOME/toulbar2/toulbar2.sh --cplex $HOME/cplex222/cplex/bin/x86-64_linux/cplex.sh \
	--i-bounds 8 12 16

# MMAP
python3 generate_scripts.py \
	--uai-dir $HOME/fabe/datasets/mmap/slippery_gripper/ --log mmap-log --script-dir mmap-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib-mmap \
	--i-bounds 10
exit
python3 generate_scripts.py \
	--uai-dir $HOME/fabe/datasets/mmap/blocks_world/ --log mmap-log --script-dir mmap-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib-mmap
python3 generate_scripts.py \
	--uai-dir $HOME/fabe/datasets/mmap/comm/ --log mmap-log --script-dir mmap-scripts \
	--fabe $HOME/fabe/fabe --aolib $HOME/aolib/aolib-mmap
