nohup java -cp moss.jar moss.Miner -s-20 -S0 -m8 -n30 -g +a -r5:6 -R -O ./2_data_preparation/moss_input.csv ./3_moss/moss_output_low.csv ./3_moss/id_files_low.csv > low.log 2>&1 &

nohup java -cp moss.jar moss.Miner -s-20 -S0 -m8 -n30 -z -g +a -r5:6 -R -O ./2_data_preparation/moss_input.csv ./3_moss/moss_output_high.csv ./3_moss/id_files_high.csv > high.log 2>&1 &
