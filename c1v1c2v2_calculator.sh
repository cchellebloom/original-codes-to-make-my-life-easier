############################ just for fun, a (C1)(V1)=(C2)(V2) calculator. It can take multiple values at once (separated by commas) and produce multiple outputs. It also tells you how much diluent to add, which is the difference between V2 and V1

############################
#!/bin/bash

# function to calculate the unknown value
calculate() {
    echo "scale=2; $1 * $2 / $3" | bc
}

# function to split a string by commas into an array
split_by_comma() {
    IFS=',' read -r -a array <<< "$1"
    echo "${array[@]}"
}

# function to process each combo of C1, V1, C2, & V2
process_entries() {
    local c1_arr=($(split_by_comma "$1"))
    local v1_arr=($(split_by_comma "$2"))
    local c2_arr=($(split_by_comma "$3"))
    local v2_arr=($(split_by_comma "$4"))
    local max_length=$(printf "%s\n" ${#c1_arr[@]} ${#v1_arr[@]} ${#c2_arr[@]} ${#v2_arr[@]} | sort -nr | head -n1)
    for ((i=0; i<max_length; i++)); do
        local C1="${c1_arr[i]:-${c1_arr[0]}}"
        local V1="${v1_arr[i]:-${v1_arr[0]}}"
        local C2="${c2_arr[i]:-${c2_arr[0]}}"
        local V2="${v2_arr[i]:-${v2_arr[0]}}"

        if [ "$C1" == "x" ]; then
            C1=$(calculate "$C2" "$V2" "$V1")
            echo "C1[$i] = $C1   (add $V1 V1, $(echo "scale=2; $V2 - $V1" | bc) diluent)"
        elif [ "$V1" == "x" ]; then
            V1=$(calculate "$C2" "$V2" "$C1")
            echo "V1[$i] = $V1   (add $V1 V1, $(echo "scale=2; $V2 - $V1" | bc) diluent)"
        elif [ "$C2" == "x" ]; then
            C2=$(calculate "$C1" "$V1" "$V2")
            echo "C2[$i] = $C2   (add $V1 V1, $(echo "scale=2; $V2 - $V1" | bc) diluent)"
        elif [ "$V2" == "x" ]; then
            V2=$(calculate "$C1" "$V1" "$C2")
            echo "V2[$i] = $V2   (add $V1 V1, $(echo "scale=2; $V2 - $V1" | bc) diluent)"
        else
            echo "C1[$i] = $C1, V1[$i] = $V1, C2[$i] = $C2, V2[$i] = $V2   (add $V1 V1, $(echo "scale=2; $V2 - $V1" | bc) diluent)"
        fi
    done
}

# check if four args are provided
if [ $# -ne 4 ]; then
    echo "Usage: $0 C1 V1 C2 V2"
    echo "Use 'x' for the unknown value. Use commas to separate multiple values."
    exit 1
fi

# process the entries
process_entries "$1" "$2" "$3" "$4"


######################################## usage examples:
######## multiple C1, same V1 and C2:
#c1v1c2v2_calculator.sh 10,3,6.5,8 5 2 x
## what the output looks like:
#V2[0] = 25.00   (add 5.00 V1, 20.00 diluent)
#V2[1] = 7.50   (add 5.00 V1, 2.50 diluent)
#V2[2] = 16.25   (add 5.00 V1, 11.25 diluent)
#V2[3] = 20.00   (add 5.00 V1, 15.00 diluent)

######## same initial concentration (C1), multiple initial volumes (V1), same final concentration (C2), calculate V2:
#c1v1c2v2_calculator.sh 10 5,2,3,3 2 x

######## multiple C1, same V2 and C2, calculate V1:
#c1v1c2v2_calculator.sh 10,3,6.5,8 x 2 10

######## multiple C1, multiple C2, same volume:
#c1v1c2v2_calculator.sh 10,3,6.5,8 x 2,2,5,5 10
